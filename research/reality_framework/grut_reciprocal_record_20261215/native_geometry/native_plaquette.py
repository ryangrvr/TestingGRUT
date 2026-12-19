"""Compare an induced quantum rotor with the integer-flux CP-12 square."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from native_band import load_cp12


CYCLE = [0, 1, 2, 3]
LOOP_EDGES = {(0, 1), (1, 2), (2, 3), (0, 3)}


def phase_band(hop, count=1024):
    phases = 2*np.pi*np.arange(count)/count
    angles = (phases[:, None]+2*np.pi*np.arange(4))/4
    laplace = 2-2*np.cos(angles)
    potential = -np.sum(hop*hop*laplace/(1+np.sqrt(1+hop*hop*laplace)), axis=1)
    coefficients = np.fft.fft(potential-np.mean(potential)).real/count
    return coefficients


def projected_rotor(coefficients, electric, cutoff, scale):
    integer = np.arange(-cutoff, cutoff+1)
    potential = coefficients[(integer[:, None]-integer[None, :]) % len(coefficients)]
    operator = potential/scale + np.diag(4*electric/scale*integer**2)
    energies, vectors = eigh(operator, subset_by_index=(0, 5))
    sine = np.diag(np.ones(len(integer)-1), -1)-np.diag(np.ones(len(integer)-1), 1)
    return spectra(energies, vectors, sine @ vectors[:, 0]/2)


def spectra(energies, vectors, shifted):
    weights = abs(vectors.T.conj() @ shifted)**2
    # Sine differs from the real skew by a common phase, which cancels here.
    strength = float(np.vdot(shifted, shifted).real)
    peak = int(np.argmax(weights[1:])+1)
    assert strength>0 and peak==1
    return {"gap": float(energies[peak]-energies[0]),
            "first_mode_fraction_of_sine_weight": float(weights[peak]/strength),
            "second_mode_gap": float(energies[2]-energies[0])}


def native_square(model, hop, electric, cutoff, scale):
    model.MASS, model.HOP, model.ELECTRIC = 1., hop, electric
    mask = sum(1 << i for i, pair in enumerate(combinations(range(4), 2)) if pair in LOOP_EDGES)
    operator, states, lookup, _ = model.build(4, 4, cutoff, masks=[mask], rewire=False)
    dense = operator.toarray()
    # Remove a constant near the observed band before rescaling.
    dense.flat[::len(dense)+1] -= 4*model.COST-4*hop**2
    energies, vectors = eigh(dense, subset_by_index=(0, 5))
    residual = float(np.max(np.linalg.norm(dense @ vectors-vectors*energies, axis=0))/scale)
    shifted = np.zeros(len(states))
    for src, state in enumerate(states):
        target = lookup.get(model.wilson_vector(4, CYCLE, state))
        if target is not None:
            shifted[target] += vectors[src, 0]/2
            shifted[src] -= vectors[target, 0]/2
    number_at_vertices = np.array([(bits & 15).bit_count() for _, bits, _ in states])
    boundary = np.array([max(map(abs, flux))==cutoff for _, _, flux in states])
    probability = vectors[:, 0]**2
    data = spectra(energies/scale, vectors, shifted)
    return {"cutoff": cutoff, "integer_Gauss_basis_dimension": len(states),
            "charge_fraction_per_vertex": float(probability @ number_at_vertices/4),
            "boundary_probability": float(probability @ boundary),
            "eigenvector_residual_over_induced_cosine": residual, **data}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cp12-model", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    model = load_cp12(args.cp12_model)
    rows = []
    for hop in (.12, .23, .40):
        coefficients = phase_band(hop)
        scale = 2*coefficients[1]
        assert scale>0
        for ratio in (.02, .08):
            electric = scale*ratio
            projected = projected_rotor(coefficients, electric, 18, scale)
            native = [native_square(model, hop, electric, cutoff, scale) for cutoff in (5, 9, 13)]
            defect = abs(native[-1]["gap"]/projected["gap"]-1)
            assert abs(native[-1]["gap"]-native[-2]["gap"])<2e-5
            assert defect<.08
            rows.append({"hop_over_mass": hop, "electric_over_induced_cosine": ratio,
                         "native_induced_cosine": float(scale), "electric": float(electric),
                         "projected_compact_rotor": projected, "full_native_integer": native,
                         "relative_gap_discrepancy": float(defect)})
    args.output.write_text(json.dumps(rows, indent=2)+"\n")


if __name__ == "__main__":
    main()
