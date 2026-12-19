"""Verify the CP-12 graph-sector canonical response and its exact gap."""

import argparse
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np

from native_band import load_cp12


def frozen_label(state):
    return state[1:]


def occupied_edges(count, mask):
    return np.array([(mask >> j) & 1 for j in range(count)], dtype=int)


def forced_edges(count, vertices, bits, flux):
    return np.array([not ((bits >> (vertices+j)) & 1) or flux[2*j] or flux[2*j+1]
                     for j in range(count)], dtype=bool)


def tensor_response(hamiltonian, capacities, weights, gap):
    """Use TT-weighted graph populations and their exact Heisenberg velocities."""
    ground = np.ones(len(capacities))/np.sqrt(len(capacities))
    independent, _ = np.linalg.qr(weights.T)
    marks = capacities @ independent
    marks -= np.mean(marks, axis=0)
    wave = ground[:, None]*marks
    gram = wave.T @ wave
    assert np.linalg.eigvalsh(gram)[0]>1e-8
    residue = np.linalg.norm((hamiltonian-gap*np.eye(len(ground))) @ wave)
    scale = np.sqrt(2*gap*np.diagonal(gram))
    normalized = wave/scale
    canonical = 2*normalized.T @ hamiltonian @ normalized
    eigenvalues, frame = np.linalg.eigh(hamiltonian)
    weight = np.sum((frame.T @ wave)**2, axis=1)
    other = np.max(abs(weight[abs(eigenvalues-gap)>1e-10]), initial=0.)
    assert max(residue, other, np.max(abs(canonical-np.eye(2))))<5e-12
    return {
        "gap_in_each_tensor_polarization": [gap, gap],
        "orthogonal_tensor_source_variances": gram.diagonal().tolist(),
        "expectation_of_coordinate_velocity_commutator_div_i": canonical.tolist(),
        "response_outside_gap": float(np.sum(weight[abs(eigenvalues-gap)>1e-10])),
        "max_eigenvector_residual": float(residue),
    }


def native_frozen_checks(native):
    vertices, active, cutoff = 5, 4, 1
    edges = list(combinations(range(vertices), 2))
    total = len(edges)
    # Verify each fiber against the actual gated CP-12 operator, not a swap surrogate.
    generator, states, _, _ = native.build(vertices, active, cutoff)
    groups = {}
    for row, state in enumerate(states):
        groups.setdefault(frozen_label(state), []).append(row)
    chosen = {}
    for (bits, flux), indices in groups.items():
        frozen = forced_edges(total, vertices, bits, flux)
        forced_count = int(np.sum(frozen))
        if forced_count in (0, 1, 2, 3) and forced_count not in chosen:
            chosen[forced_count] = (bits, flux, indices, frozen)
    assert len(chosen)==4

    position = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.],
                         [1., 1., 1.], [.26, -.4, 1.4]])
    start, end = np.array(edges).T
    directions = position[end]-position[start]
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    centers = (position[end]+position[start])/2
    rows = []
    for forced_count, (bits, flux, indices, frozen) in sorted(chosen.items()):
        free, mobile = total-forced_count, active-forced_count
        offset = (native.COST*active+2*native.MASS*(bits & ((1 << vertices)-1)).bit_count()
                  +native.ELECTRIC/2*sum(value**2 for value in flux))
        block = generator[indices, :][:, indices].toarray()-offset*np.eye(len(indices))
        capacities = np.array([occupied_edges(total, states[k][0])[~frozen] for k in indices])
        assert len(indices)==comb(free, mobile)
        assert np.max(abs(block.sum(axis=1)))<4e-14
        spectrum = np.linalg.eigvalsh(block)
        labels = range(min(mobile, free-mobile)+1)
        mult = [comb(free, r)-(comb(free, r-1) if r else 0) for r in labels]
        energies = [native.GAMMA/total*r*(free+1-r) for r in labels]
        defect = float(np.max(abs(spectrum-np.repeat(energies, mult))))
        gap = native.GAMMA*free/total
        assert defect<4e-14
        row = {"forced_edges": forced_count, "movable_labels": free, "mobile_present": mobile,
               "basis_size": len(indices), "gap": gap, "multiplicities": mult,
               "spectrum": energies, "largest_spectral_error": defect,
               "wave_response": []}
        for k in (.25, .75, 1.5):
            phase = np.cos(k*centers[:, 2])
            probe = np.stack((directions[:, 0]**2-directions[:, 1]**2,
                              2*directions[:, 0]*directions[:, 1]))*phase
            probe = probe[:, ~frozen]
            probe -= np.mean(probe, axis=1, keepdims=True)
            response = tensor_response(block, capacities, probe, gap)
            row["wave_response"].append({"charted_wave_number": k, **response})
        rows.append(row)
    return {"full_native_basis_dimension": len(states), "fibers": rows}


def local_swap_control():
    """A finite-range swap preserves the linear occupation response subspace."""
    slots, active = 12, 4
    labels = list(combinations(range(slots), active))
    capacities = np.array([[i in row for i in range(slots)] for row in labels], dtype=int)
    lookup = {row: i for i, row in enumerate(labels)}
    action = np.zeros((len(labels), len(labels)))
    for col, population in enumerate(capacities):
        for i in range(slots):
            j = (i+1) % slots
            if population[i]==population[j]:
                continue
            move = population.copy()
            move[i], move[j] = move[j], move[i]
            row = lookup[tuple(np.flatnonzero(move))]
            action[row, col] -= 1
            action[col, col] += 1
    checks = []
    for harmonic in range(1, 5):
        k = 2*np.pi*harmonic/slots
        weight = np.cos(k*np.arange(slots))
        prepared = capacities @ weight/np.sqrt(len(labels))
        frequency = 2-2*np.cos(k)
        residual = float(np.linalg.norm(action @ prepared-frequency*prepared))
        assert residual<2e-12
        checks.append({"wave_number": k, "exact_frequency": frequency,
                       "residual_from_full_swap_hamiltonian": residual})
    return {"local_ring_checks": checks,
            "frequency_ratio_for_halved_wave_number_at_size_64": float(
                np.sin(np.pi/64)**2/np.sin(np.pi/128)**2)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cp12-model", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    model = load_cp12(args.cp12_model)
    result = {"native_records": native_frozen_checks(model),
              "local_swap_comparison": local_swap_control()}
    args.output.write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
