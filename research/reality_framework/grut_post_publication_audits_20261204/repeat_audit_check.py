"""Check two timed faults at one unknown site under a fixed three-site Hamiltonian.

The four-state work register can return to zero by writing to a finite
three-state record. Faults are explicit X kicks. The identity reference never
interacts. Check all placements, both labels, the matched cuts and timing.
"""

import json
from itertools import product

import numpy as np
from scipy.sparse import csr_matrix, diags, kron
from scipy.sparse.linalg import expm_multiply


N_SITES = 3
LOCAL_DIM = 24
DIM = LOCAL_DIM ** N_SITES
RATES = (2.0, np.sqrt(6), np.sqrt(6), 2.0)
TRANSFER_TIME = np.pi / 2
TOLERANCE = 1e-10


def local_index(data, work, count):
    return (4 * data + work) * 3 + count


def exchange_table(background, count):
    return (
        local_index(1 - background, 0, count),
        local_index(1 - background, 1, count),
        local_index(background, 2, count),
        local_index(background, 3, count),
        local_index(background, 0, count + 1),
    )


def tensor_hamiltonian(archive_transfer=True):
    result = csr_matrix((DIM, DIM))
    for site, background in product(range(N_SITES), (0, 1)):
        local = np.zeros((LOCAL_DIM, LOCAL_DIM))
        for count in (0, 1):
            chain = exchange_table(background, count)
            for edge, (start, stop) in enumerate(zip(chain[:-1], chain[1:], strict=True)):
                if edge == 3 and not archive_transfer:
                    continue
                local[start, stop] = local[stop, start] = RATES[edge]
        guard = diags((np.arange(LOCAL_DIM) // 12 == background).astype(float), format="csr")
        factors = [guard] * N_SITES
        factors[site] = csr_matrix(local)
        result += kron(kron(factors[0], factors[1], format="csr"), factors[2], format="csr")
    assert (result - result.T).nnz == 0
    return result


def encoded_record(archive_counts):
    """Columns specify the codeword associated with each independent reference state."""
    states = np.zeros((DIM, 2), dtype=complex)
    for label in (0, 1):
        digits = [local_index(label, 0, count) for count in archive_counts]
        index = np.ravel_multi_index(digits, (LOCAL_DIM,) * N_SITES)
        states[index, label] = 1
    return states


def expected_output(site, count):
    archive_counts = [0] * N_SITES
    archive_counts[site] = count
    return encoded_record(archive_counts)


def bit_flip(states, site):
    registers = states.reshape(LOCAL_DIM ** site, 2, 12, LOCAL_DIM ** (N_SITES - site - 1), 2)
    return registers[:, ::-1, :, :, :].reshape(states.shape)


def evolve(hamiltonian, states, time):
    return expm_multiply((-1j * time) * hamiltonian, states, traceA=0.0)


def bell_and_record_fidelity(states, target):
    return float(abs(np.vdot(target, states) / 2) ** 2)


def two_rounds(hamiltonian, blank, site, first_time, second_time):
    first = evolve(hamiltonian, bit_flip(blank, site), first_time)
    second = evolve(hamiltonian, bit_flip(first, site), second_time)
    return first, second


def run():
    hamiltonian = tensor_hamiltonian()
    blank = expected_output(0, 0)
    assert np.linalg.norm(hamiltonian @ blank) == 0
    scheduled = []
    for site in range(N_SITES):
        first, second = two_rounds(hamiltonian, blank, site, TRANSFER_TIME, TRANSFER_TIME)
        first_fidelity = bell_and_record_fidelity(first, expected_output(site, 1))
        second_fidelity = bell_and_record_fidelity(second, expected_output(site, 2))
        assert max(abs(first_fidelity - 1), abs(second_fidelity - 1)) < TOLERANCE
        third_input = bit_flip(second, site)
        assert np.linalg.norm(hamiltonian @ third_input) < TOLERANCE
        scheduled.append({"fault_site": site, "first_fidelity": first_fidelity,
                          "second_fidelity": second_fidelity})
    cut = tensor_hamiltonian(archive_transfer=False)
    _, second_cut = two_rounds(cut, blank, 0, TRANSFER_TIME, TRANSFER_TIME)
    cut_fidelity = bell_and_record_fidelity(second_cut, expected_output(0, 2))
    assert cut_fidelity < TOLERANCE

    # Exploratory comparison at the same scheduled times with a moved fault.
    first_at_zero = evolve(hamiltonian, bit_flip(blank, 0), TRANSFER_TIME)
    second_at_one = evolve(hamiltonian, bit_flip(first_at_zero, 1), TRANSFER_TIME)
    different_site_fidelity = bell_and_record_fidelity(second_at_one, encoded_record((1, 1, 0)))

    offsets = []
    for first_ratio, second_ratio in ((0.9, 1.0), (0.9, 0.9), (1.1, 1.1)):
        t1, t2 = first_ratio * TRANSFER_TIME, second_ratio * TRANSFER_TIME
        _, result = two_rounds(hamiltonian, blank, 0, t1, t2)
        actual = bell_and_record_fidelity(result, expected_output(0, 2))
        prediction = float(np.sin(t1) ** 8 * np.sin(t2) ** 8)
        assert abs(actual - prediction) < TOLERANCE
        offsets.append({"time_ratios": [first_ratio, second_ratio],
                        "measured_fidelity": actual, "prediction": prediction})

    return {"full_dimension": DIM, "hamiltonian_hermitian": True,
            "blank_healthy_stationary": True, "scheduled": scheduled,
            "cut_archive_transfer_fidelity": cut_fidelity,
            "third_kick_stalls_at_exhausted_capacity": True,
            "different_site_exploratory_fidelity": different_site_fidelity,
            "timing_diagnostic": offsets, "numeric_tolerance": TOLERANCE}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
