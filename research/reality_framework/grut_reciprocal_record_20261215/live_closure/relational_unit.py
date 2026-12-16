"""Exact finite tests for a distinction, an internal witness, and a readable unit."""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, eigh


I = np.eye(2)
X = np.array([[0., 1.], [1., 0.]])


def evolve(matrix, time):
    energy, basis = eigh(matrix)
    return (basis * np.exp(-1j * energy * time)) @ basis.conj().T


def distance(left, right):
    return float(np.sum(abs(np.linalg.eigvalsh(left - right))) / 2)


def minimal_write():
    # The |0,1> combination is missing. The blank also serves as outcome zero.
    pairs = ((0, 0), (1, 0), (1, 1))
    boolean_receivers = []
    for size in (2, 3):
        for sector in itertools.product(range(2), repeat=size):
            for readout in itertools.product(range(2), repeat=size):
                ready = [i for i in range(size) if readout[i] == 0]
                if {sector[i] for i in ready} != {0, 1}:
                    continue
                for mapping in itertools.permutations(range(size)):
                    if any(sector[i] != sector[mapping[i]] for i in range(size)):
                        continue
                    if any(readout[mapping[a]] != readout[mapping[b]] for a, b in itertools.product(ready, repeat=2)
                           if sector[a] != sector[b]):
                        boolean_receivers.append((size, sector, readout, mapping))
    assert all(item[0] == 3 for item in boolean_receivers) and boolean_receivers
    hamiltonian = np.zeros((3, 3))
    hamiltonian[1, 2] = hamiltonian[2, 1] = 1.
    write = evolve(hamiltonian, np.pi / 2)
    records = abs(write[:, :2])**2
    assert np.max(abs(records - np.array([[1., 0.], [0., 0.], [0., 1.]]))) < 1e-14
    independent_flip = all((s, 1 - w) in pairs for s, w in pairs)
    assert not independent_flip
    return {"minimal_closed_write_dimension": 3, "legal_three_state_protocols_with_labels": len(boolean_receivers),
            "source_witness_pairs": pairs, "write_probabilities_from_the_two_ready_states": records.tolist(),
            "independent_receiver_flip_on_all_labels": independent_flip}


def controlled_flip(control, receiver):
    block = np.zeros((8, 8))
    for number, state in enumerate(itertools.product(range(2), repeat=3)):
        addressed = list(state)
        if control is not None:
            addressed[receiver] ^= addressed[control]
        target = 4 * addressed[0] + 2 * addressed[1] + addressed[2]
        block[target, number] = 1
    return block


def unitary_clock(first, second):
    internal = .37 * np.kron(X, X)
    i8 = np.eye(8)
    gates = controlled_flip(first, 2), controlled_flip(second, 2)
    frame = block_diag(i8, gates[0], gates[1] @ gates[0])
    route = np.array([[0., 1., 0.], [1., 0., 1.], [0., 1., 0.]])
    bare = np.kron(np.eye(3), np.kron(internal, I)) + np.kron(route, i8)
    hamiltonian = frame @ bare @ frame.T
    parity = np.diag([(-1)**(a ^ b) for _, a, b, _ in itertools.product(range(3), range(2), range(2), range(2))])
    assert np.max(abs(hamiltonian @ parity - parity @ hamiltonian)) == 0
    return hamiltonian, internal


def prepared(parity, receiver=0):
    state = np.zeros((24, 24))
    for a in (0, 1):
        k = a * 4 + (a ^ parity) * 2 + receiver
        state[k, k] = .5
    return state


def outside(density):
    # Order the clock and witness together, then trace the four interior states.
    ordered = density.reshape(3, 4, 2, 3, 4, 2).transpose(0, 2, 1, 3, 5, 4)
    return np.trace(ordered.reshape(6, 4, 6, 4), axis1=1, axis2=3)


def clock_readouts():
    time = np.pi / np.sqrt(2)
    both, inner = unitary_clock(0, 1)
    direct = evolve(both, time)
    answers = []
    for witness in (0, 1):
        for logical in (0, 1):
            initial = prepared(logical, witness)
            external = outside(direct @ initial @ direct.conj().T)
            index = 4 + (logical ^ witness)
            probability = float(external[index, index].real)
            answers.append({"logical_parity": logical, "initial_witness": witness,
                            "probability_of_internal_clock_completion_and_correct_witness": probability})
            assert probability > 1. - 1e-13
    absence = []
    for contacts in ((0, None), (None, 1)):
        reduced, _ = unitary_clock(*contacts)
        pickup = evolve(reduced, time)
        arm = [outside(pickup @ prepared(s) @ pickup.conj().T) for s in (0, 1)]
        absence.append(distance(*arm))
    assert max(absence) < 1e-13
    initial = np.zeros(24, dtype=complex)
    initial[[0, 2, 4, 6]] = np.array([1., 1j, -1j, 2.]) / np.sqrt(7)
    reference_internal = initial[:8:2]
    largest_error = 0.
    for passages in (1, 2, 8, 64):
        elapsed = 2 * passages * time
        restored = evolve(both, elapsed) @ initial
        expected = np.zeros(24, dtype=complex)
        expected[:8:2] = evolve(inner, elapsed) @ reference_internal
        largest_error = max(largest_error, float(np.linalg.norm(restored - expected)))
    # A pure state of fixed parity is preserved up to the live internal Hamiltonian.
    pure_fixed = np.zeros(24, dtype=complex)
    pure_fixed[[2, 4]] = np.array([1., 1j]) / np.sqrt(2)
    target = np.zeros(24, dtype=complex)
    target[17:24:2] = evolve(inner, time) @ pure_fixed[:8:2]
    preservation = np.linalg.norm(direct @ pure_fixed + target)
    assert preservation < 1e-13 and largest_error < 1e-11
    return {"single_contact_trace_distances": absence, "completed_readouts": answers,
            "relative_readout_time": time, "max_witness_reset_and_internal_trajectory_error_through_64_cycles": largest_error,
            "fixed_parity_pure_internal_state_transfer_error": float(preservation)}


def encode_release_read():
    """One Hamiltonian moves an initial source value into a two-part parity."""
    # Register order is source, first interior, second interior.
    gate_pairs = ((0, 1), (2, 1), (1, 0), (2, 0),   # encode and blank the source
                  (1, 0), (2, 0),                 # read the parity into it
                  (2, 0), (1, 0))                 # return it blank
    partial = [np.eye(8)]
    for control, receiver in gate_pairs:
        partial.append(controlled_flip(control, receiver) @ partial[-1])
    steps = len(gate_pairs)
    coupling = np.sqrt(np.arange(1, steps + 1) * np.arange(steps, 0, -1)) / 2
    clock = np.diag(coupling, 1) + np.diag(coupling, -1)
    frame = block_diag(*partial)
    local = .23 * np.kron(np.eye(4), X)
    h = frame @ (np.kron(clock, np.eye(8)) + np.kron(np.eye(steps + 1), local)) @ frame.T
    labels = np.asarray(list(itertools.product(range(2), repeat=3)))
    logical = frame @ np.kron(np.eye(steps + 1), np.diag((-1)**labels[:, 0])) @ frame.T
    assert np.linalg.norm(h @ logical - logical @ h) < 1e-13
    actions = []
    for position, receipt in ((4, "unit formed and source available"),
                              (6, "joint content read"),
                              (8, "source blank and unit retained")):
        fraction = position / steps
        time = 2 * np.arcsin(np.sqrt(fraction))
        propagator = evolve(h, time)
        populations = []
        for s in (0, 1):
            data = (propagator[:, 4 * s] + propagator[:, 4 * s + 1]) / np.sqrt(2)
            block = data[8 * position:8 * (position + 1)]
            population = abs(block)**2
            clock_probability = np.sum(population)
            expected = (labels[:, 0] == (s if position == 6 else 0))
            expected &= labels[:, 1] ^ labels[:, 2] == s
            fidelity = float(np.sum(population[expected]) / clock_probability)
            interior = (block / np.sqrt(clock_probability)).reshape(2, 2, 2)
            first = np.einsum("sab,scb->ac", interior, interior.conj())
            second = np.einsum("sab,sac->bc", interior, interior.conj())
            port_error = max(distance(first, I / 2), distance(second, I / 2))
            assert fidelity > 1 - 1e-13 and port_error < 1e-13
            populations.append({"source_before_formation": s, "clock_probability": float(clock_probability),
                                "correct_joint_record_given_clock": fidelity,
                                "maximum_single_port_distance_from_mixed": port_error})
        actions.append({"receipt": receipt, "clock_position": position, "model_time": float(time),
                        "per_input": populations})
    return actions


def commutator_square():
    # The four corners retain the same two binary values under vertex rephasings.
    phi = .73
    horizontal = np.kron(X, I)
    vertical = block_diag(X, np.array([[0., np.exp(-1j * phi)], [np.exp(1j * phi), 0.]]))
    start = np.eye(4)[:, 0]
    turn = vertical @ horizontal @ vertical @ horizontal @ start
    first = horizontal @ vertical @ start
    second = vertical @ horizontal @ start
    contrast = np.vdot(first, second)
    phases = np.diag(np.exp(1j * np.array([.19, -.43, .28, .66])))
    h = phases @ horizontal @ phases.conj().T
    v = phases @ vertical @ phases.conj().T
    changed = np.vdot(start, v @ h @ v @ h @ start)
    assert abs(changed - turn[0]) < 1e-14
    assert abs(contrast - np.exp(1j * phi)) < 1e-14
    return {"ordering_phase_radians": float(np.angle(contrast)),
            "same_endpoint_probability_each_order": [float(abs(state[3])**2) for state in (first, second)],
            "even_internal_comparator_probability": float((1 + contrast.real) / 2),
            "signed_internal_comparator_signal": float(contrast.imag),
            "phase_defect_under_vertex_rephasing": float(abs(changed - turn[0]))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = {"two_alternatives_and_a_receiver": minimal_write(),
            "bounded_internal_parity_and_autonomous_receipt": clock_readouts(),
            "autonomous_formation_read_and_release": encode_release_read(),
            "independent_updates_and_first_ordering_loop": commutator_square()}
    args.output.write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main()
