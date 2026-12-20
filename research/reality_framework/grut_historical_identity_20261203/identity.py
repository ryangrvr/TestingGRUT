"""Local stationary unitary repair of one bit flip with a distributed audit."""

import argparse
import json
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix, eye, kron
from scipy.sparse.linalg import expm_multiply


COUPLINGS = (np.sqrt(3.), 2., np.sqrt(3.))
SIZES = (3, 5, 9, 33, 129)
RATIOS = np.array([0.90, 1., 1.10])
TRANSFER_TIME = np.pi / 2
TOLERANCE = 1e-10


class Configuration(NamedTuple):
    data: int
    audit: tuple[int, ...]


def bit(data, site):
    return (data >> site) & 1


def stages(n, label, site):
    healthy = ((1 << n) - 1) * label
    damaged = healthy ^ (1 << site)
    states = []
    for phase in range(4):
        audit = [0] * n
        audit[site] = phase
        states.append(Configuration(damaged if phase < 2 else healthy, tuple(audit)))
    return states


def transitions(state):
    n = len(state.audit)
    for site, record in enumerate(state.audit):
        left = bit(state.data, (site - 1) % n)
        right = bit(state.data, (site + 1) % n)
        if left != right:
            continue
        disagreement = bit(state.data, site) != left
        phase = record + (0 if disagreement else 4)
        possibilities = {
            0: ((1, False, 0),),
            1: ((0, False, 0), (2, True, 1)),
            6: ((1, True, 1), (3, False, 2)),
            7: ((2, False, 2),),
        }
        for target, flip, edge in possibilities.get(phase, ()):
            audit = list(state.audit)
            audit[site] = target
            data = state.data ^ ((1 << site) if flip else 0)
            yield Configuration(data, tuple(audit)), COUPLINGS[edge]


def chain(couplings):
    return np.diag(couplings, 1) + np.diag(couplings, -1)


def check_local_sectors(n):
    seen = set()
    for label in (0, 1):
        no_fault = Configuration(((1 << n) - 1) * label, (0,) * n)
        assert not list(transitions(no_fault))
        seen.add(no_fault)
        for site in range(n):
            block = stages(n, label, site)
            assert not (seen & set(block))
            seen.update(block)
            for column, state in enumerate(block):
                expected = {}
                if column > 0:
                    expected[block[column - 1]] = COUPLINGS[column - 1]
                if column < 3:
                    expected[block[column + 1]] = COUPLINGS[column]
                assert dict(transitions(state)) == expected
    assert len(seen) == 2 * (1 + 4 * n)
    return {"sites": n, "identity_sector_dim_per_label": 1 + 4 * n,
            "all_checked_local_columns": len(seen), "starting_one_fault_placements": n}


def tensor_term(factors):
    result = csr_matrix([[1.]])
    for factor in factors:
        result = kron(result, factor, format="csr")
    return result


def tensor_oracle(n):
    idle = eye(8, format="csr")
    full = csr_matrix((8**n, 8**n))
    for site in range(n):
        for background in (0, 1):
            agreed = 4 * background
            disagreed = 4 * (1 - background)
            neighbor = csr_matrix(np.diag([float(i // 4 == background) for i in range(8)]))
            pairs = ((disagreed, disagreed + 1), (disagreed + 1, agreed + 2), (agreed + 2, agreed + 3))
            for (start, end), coupling in zip(pairs, COUPLINGS, strict=True):
                step = csr_matrix(([coupling, coupling], ([start, end], [end, start])), shape=(8, 8))
                factors = [idle] * n
                factors[(site - 1) % n] = neighbor
                factors[(site + 1) % n] = neighbor
                factors[site] = step
                full += tensor_term(factors)
    assert (full - full.T).nnz == 0
    return full.tocsc()


def basis_index(state):
    index = 0
    for site, record in enumerate(state.audit):
        index = 8 * index + 4 * bit(state.data, site) + record
    return index


def bell_check():
    full = tensor_oracle(3)
    error = 0.
    for label in (0, 1):
        no_fault = Configuration(label * 7, (0,) * 3)
        assert full.getcol(basis_index(no_fault)).nnz == 0
        for site in range(3):
            for state in stages(3, label, site):
                column = full.getcol(basis_index(state)).toarray().ravel()
                for target, rate in transitions(state):
                    index = basis_index(target)
                    error = max(error, abs(column[index] - rate))
                    column[index] = 0.
                assert np.count_nonzero(column) == 0

    start = np.zeros((512, 2), dtype=complex)
    target = start.copy()
    for label in (0, 1):
        block = stages(3, label, 0)
        start[basis_index(block[0]), label] = 1 / np.sqrt(2.)
        target[basis_index(block[3]), label] = 1 / np.sqrt(2.)
    out = expm_multiply(-1j * TRANSFER_TIME * full, start, traceA=0.)
    fidelity = abs(np.vdot(target, out)) ** 2
    assert error < TOLERANCE and abs(fidelity - 1.) < TOLERANCE
    return {"full_dimension": int(full.shape[0]), "compared_physical_columns": 26,
            "maximum_column_error": error, "bell_and_audit_fidelity_at_transfer": fidelity}


def no_audit_star():
    h = np.zeros((8, 8))
    for data in range(8):
        for site in range(3):
            if bit(data, (site - 1) % 3) == bit(data, (site + 1) % 3):
                h[data, data ^ (1 << site)] = 1.
    block = [0, 1, 2, 4]
    other = [3, 5, 6, 7]
    assert not np.any(h[np.ix_(block, other)])
    assert np.array_equal(h[0, block], [0., 1., 1., 1.])
    out = expm(-1j * h * np.pi / (2 * np.sqrt(3.)))
    success = abs(out[0, 1]) ** 2
    assert abs(success - 1 / 3) < TOLERANCE
    return {"three_cycle_single_fault_healthy_probability_ceiling": 1 / 3,
            "probability_at_first_peak": success, "seed_dark_weight": 2 / 3}


def logical_leak():
    output = []
    for label in (0, 1):
        h = np.zeros((8, 8))
        for tag in (0, 1):
            for phase, rate in enumerate(COUPLINGS):
                start = 2 * phase + tag
                arrival_tag = tag ^ label if phase == 2 else tag
                end = 2 * (phase + 1) + arrival_tag
                h[start, end] = h[end, start] = rate
        output.append(expm(-1j * h * TRANSFER_TIME)[:, 0])
    audit_by_label = np.array(output)[:, 6:8]
    restored = np.sum(np.abs(audit_by_label) ** 2, axis=1)
    coherence = np.vdot(audit_by_label[0], audit_by_label[1])
    fidelity = (restored.sum() + 2 * coherence.real) / 4
    assert np.allclose(restored, 1., atol=TOLERANCE, rtol=0.)
    assert abs(fidelity - .5) < TOLERANCE
    return {"restored_for_both_classical_labels": restored.tolist(),
            "bell_fidelity_after_tracing_leaked_label": fidelity}


def fault_controls():
    phase_error = np.vdot([1., 1.], [1., -1.]) / 2
    neighboring_flips = Configuration(0b00011, (0,) * 5)
    assert not list(transitions(neighboring_flips))
    served = stages(5, 0, 0)[3]
    spent = Configuration(served.data ^ 1, served.audit)
    assert not list(transitions(spent))
    return {"undetected_phase_fault_bell_fidelity": abs(phase_error) ** 2,
            "adjacent_bit_flips_five_cycle_success": 0., "same_site_second_fault_without_reset_success": 0.,
            "no_audit_control": no_audit_star(), "logical_leak_control": logical_leak()}


def registered_window():
    tuned, equal = chain(COUPLINGS), chain((1., 1., 1.))
    rows = []
    for ratio in RATIOS:
        time = ratio * TRANSFER_TIME
        out = expm(-1j * time * tuned)[:, 0]
        terminal = abs(out[3]) ** 2
        closed_form = np.sin(time) ** 6
        assert abs(terminal - closed_form) < TOLERANCE
        rows.append({"t_over_transfer_time": ratio, "healed_probability": float(sum(abs(out[2:]) ** 2)),
                     "audit_and_action_probability": terminal,
                     "terminal_probability_uniform_couplings": abs(expm(-1j * time * equal)[3, 0]) ** 2,
                     "analytic_terminal_probability": closed_form})
    assert min(row["audit_and_action_probability"] for row in rows) >= .90
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records = {"local_sector_checks": [check_local_sectors(n) for n in SIZES],
               "scheduled_readouts": registered_window(), "full_tensor_oracle": bell_check(),
               "controls": fault_controls(), "transfer_time": TRANSFER_TIME,
               "healthy_configuration_to_damaged_matrix_element": COUPLINGS[1]}
    args.output.write_text(json.dumps(records, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
