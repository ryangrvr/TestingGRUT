"""Closed repetition-record repair, finite stores and readout disturbance."""

from itertools import product
from math import cos, pi, sin, sqrt
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.linalg import expm
from scipy.sparse import diags

from assembly import evolve, real_symmetric, TOLERANCE


PAULI_X = np.array([[0., 1.], [1., 0.]])
IDENTITY = np.eye(2)
ETA = .25


def history_position(tape, syndrome):
    return 2 * len(tape) + int(syndrome > 0)


def physical_bits(history, syndrome):
    aligned = 7 if history else 0
    return aligned ^ (1 << (syndrome - 1)) if syndrome else aligned


def parse_physical_bits(bits):
    majority = int(bits.bit_count() >= 2)
    changed = bits ^ (7 if majority else 0)
    return majority, changed.bit_length()


def stored_energy(tape, syndrome, packets):
    used = len(tape)
    fault_reserve = packets - used - int(syndrome > 0)
    work_reserve = packets - used
    defect = int(syndrome > 0)
    spent_energy = 2 * used
    return fault_reserve + work_reserve + defect + spent_energy


def programme(packets, *, disable_work=False, excess_fault=0.):
    tape_states = [(tape, syndrome)
                   for k in range(packets + 1)
                   for tape in product(range(1, 4), repeat=k)
                   for syndrome in (range(4) if k < packets else (0,))]
    labels = [(b, tape, syndrome) for b in (0, 1) for tape, syndrome in tape_states]
    location = {entry: i for i, entry in enumerate(labels)}
    rows, cols, strengths = [], [], []

    def transition(i, target, rate):
        rows.append(i)
        cols.append(location[target])
        strengths.append(rate)

    for i, (b, tape, syndrome) in enumerate(labels):
        if len(tape) == packets:
            continue
        if syndrome == 0:
            for site in range(1, 4):
                transition(i, (b, tape, site), 1 / sqrt(3))
        elif not disable_work:
            transition(i, (b, tape + (syndrome,), 0), 1.)
        if syndrome and excess_fault:
            data = physical_bits(b, syndrome)
            for j in range(3):
                altered_b, altered_syndrome = parse_physical_bits(data ^ (1 << j))
                target = (altered_b, tape, altered_syndrome)
                if altered_syndrome and i < location[target]:
                    transition(i, target, excess_fault)

    energies = np.array([stored_energy(tape, syndrome, packets) for _, tape, syndrome in labels])
    assert np.array_equal(energies[rows], energies[cols])
    assert np.all(energies == 2 * packets)
    assert all(parse_physical_bits(physical_bits(b, s)) == (b, s) for b, _, s in labels)
    h = real_symmetric(len(labels), np.asarray(rows, dtype=int), np.asarray(cols, dtype=int),
                       np.asarray(strengths))
    return labels, location, h


def ladder(packets):
    weights = np.ones(2 * packets)
    return diags((weights, weights), (-1, 1), shape=(2 * packets + 1, 2 * packets + 1),
                 format="csr")


def probability_flow(h, psi, ranks, boundary):
    inner, outside = ranks <= boundary, ranks > boundary
    return float(2 * np.imag(np.vdot(psi[outside], (h @ (psi * inner))[outside])))


def record_correction(packets):
    """Compare amplitudes, record weights and net currents with the full tape."""
    labels, lookup, h = programme(packets)
    rank = np.array([history_position(tape, s) for _, tape, s in labels])
    sizes = np.bincount(rank[:len(labels)//2])
    l = ladder(packets)
    full = evolve(h, lookup[(0, (), 0)], pi)
    reduced = evolve(l, 0, pi)
    error = 0.
    for i, (b, tape, syndrome) in enumerate(labels):
        grade = history_position(tape, syndrome)
        expected = 0. if b else reduced[grade] / sqrt(sizes[grade])
        error = max(error, abs(full[i] - expected))
    currents = []
    for boundary in range(2 * packets):
        jf = probability_flow(h, full, rank, boundary)
        jr = probability_flow(l, reduced, np.arange(2*packets+1), boundary)
        assert abs(jf - jr) < TOLERANCE
        currents.append(jf)
    assert error < TOLERANCE
    return {"labelled_register_states": len(labels), "grade_multiplicities": sizes.tolist(),
            "full_amplitude_residual": float(error), "current_at_pi": currents}


def pointer_matrix(psi):
    wave = psi.reshape(-1, 2)
    return wave.T @ wave.conj()


def trace_distance(a, b):
    return float(np.abs(np.linalg.eigvalsh(a - b)).sum() / 2)


def reference_fidelity(psi0, psi1, revert_angle=None):
    """Trace the spent tape and pointer after a reversible majority/syndrome decoder."""
    half = len(psi0) // 4
    wave = np.stack((psi0, psi1)).reshape(2, 2, half, 2) / sqrt(2)
    if revert_angle is not None:
        for b in (0, 1):
            reverse = cos(revert_angle) * IDENTITY + 1j * (-1)**b * sin(revert_angle) * PAULI_X
            wave[:, b] = wave[:, b] @ reverse.T
    bell_amplitude = (wave[0, 0] + wave[1, 1]) / sqrt(2)
    return float(np.sum(np.abs(bell_amplitude)**2))


def finite_trial(*, disable_work=False, excess_fault=0., reader=ETA):
    packets = 2
    labels, find, h = programme(packets, disable_work=disable_work, excess_fault=excess_fault)
    history = np.array([b for b, _, _ in labels])
    completed = np.array([len(tape) == packets and syndrome == 0 for _, tape, syndrome in labels])
    tape_sizes = np.array([len(tape) for _, tape, _ in labels])
    ready = np.zeros((len(labels)*2, 2))
    for b in (0, 1):
        ready[2 * find[(b, (), 0)], b] = 1
    generator = np.kron(h.toarray(), IDENTITY) + reader * np.kron(np.diag(1-2*history), PAULI_X)
    final0, final1 = (expm(-1j * pi * generator) @ ready).T
    p0 = np.sum(np.abs(final0.reshape(-1, 2))**2, axis=1)
    p1 = np.sum(np.abs(final1.reshape(-1, 2))**2, axis=1)
    assert abs(p0.sum() - 1.) < TOLERANCE and abs(p1.sum() - 1.) < TOLERANCE
    assert abs(p0[completed].sum()-p1[completed].sum()) < TOLERANCE
    code_wrong = float(p0[history != 0].sum())
    reference_lost = reference_fidelity(final0, final1)
    reference_restored = reference_fidelity(final0, final1, reader * pi)
    return {"two_repairs": float(p0[completed].sum()), "wrong_history": code_wrong,
            "wrong_history_and_complete": float(p0[completed & (history != 0)].sum()),
            "expected_spent_work": float(np.dot(p0, tape_sizes)),
            "pointer_contrast": trace_distance(pointer_matrix(final0), pointer_matrix(final1)),
            "reference_fidelity_pointer_traced": reference_lost,
            "reference_fidelity_pointer_coherent_inverse": reference_restored,
            "energy_shell": 4}


def tape_sizes():
    rows = []
    for packets in (1, 2, 4, 8, 16, 32, 64, 128):
        duration = pi * packets / 2
        clock = np.arange(2 * packets + 1)
        final = evolve(ladder(packets), 0, duration)
        probabilities = np.abs(final)**2
        used = clock // 2
        rows.append({"supplied_pairs_of_packets": packets, "time": duration,
                     "fully_restored_probability": float(probabilities[-1]),
                     "expected_fraction_of_work_used": float(np.dot(probabilities, used / packets)),
                     "probability_at_least_half_work_used": float(probabilities[2*((packets+1)//2):].sum())})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    path = parser.parse_args().output
    baseline = finite_trial()
    closed_formula = ((cos(sqrt(3)*pi) - 3*cos(pi) + 2)/6)**2
    assert abs(baseline["two_repairs"] - closed_formula) < TOLERANCE
    assert baseline["wrong_history"] < TOLERANCE
    assert abs(baseline["pointer_contrast"]-abs(sin(2*ETA*pi))) < TOLERANCE
    assert abs(baseline["reference_fidelity_pointer_traced"]-(1+cos(2*ETA*pi))/2) < TOLERANCE
    assert abs(baseline["reference_fidelity_pointer_coherent_inverse"]-1) < TOLERANCE
    no_work = finite_trial(disable_work=True)
    assert no_work["two_repairs"] < TOLERANCE
    unread = finite_trial(reader=0.)
    assert abs(unread["reference_fidelity_pointer_traced"]-1) < TOLERANCE
    result = {"history": baseline, "analytical_two_repairs": closed_formula,
              "disabled_work": no_work, "reader_disabled": unread,
              "full_tape_reduction": record_correction(2),
              "adverse_extra_flip": {str(eps): finite_trial(excess_fault=eps)
                                     for eps in (0., .025, .075, .15)},
              "packet_scaling": tape_sizes(),
              "declared_gate": baseline["two_repairs"] >= .8 and baseline["pointer_contrast"] >= .99}
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
