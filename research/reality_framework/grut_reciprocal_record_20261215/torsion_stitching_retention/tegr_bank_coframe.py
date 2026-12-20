"""Spatial torsion and the finite-pump interpretation of a relative bank lock."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.sparse import diags, eye, kron

PARENT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(PARENT / name) for name in ("coframe_frontier", "viability")]
from continuous_coframe import INERTIA, SYMMETRIC, TRACE, linear_einstein
from finite_carriers import WitnessPair


KAPPA = 16.0
LOCK = KAPPA**2 / INERTIA
EYE = np.eye(3)
UNITS = np.eye(9).reshape(9, 3, 3)
ROTATIONS = np.array([np.outer(EYE[i], EYE[j]) - np.outer(EYE[j], EYE[i])
                      for i, j in ((0, 1), (0, 2), (1, 2))])


def torsion_form(coframes, difference):
    outer = np.einsum("i,arj->arij", difference, coframes)
    torsion = outer - outer.swapaxes(-1, -2)
    trace = np.einsum("aiij->aj", torsion)
    return (.25 * np.einsum("aijk,bijk->ab", torsion, torsion)
            + .5 * np.einsum("aijk,bkji->ab", torsion, torsion) - trace @ trace.T)


def chart(side):
    modes = 2 * np.pi * np.fft.fftfreq(side)
    offsets = np.stack(np.meshgrid(modes, modes, modes, indexing="ij"), axis=-1).reshape(-1, 3)
    errors = {
        "rotation_null": 0.,
        "longitudinal_relabel_null": 0.,
        "transverse_relabel_null": 0.,
        "torsion_vs_einstein_Hessian": 0.,
        "clock_and_shift_preservation": 0.,
        "normalized_tt_squared_dispersion": 0.,
        "conformal_energy_coefficient_plus_two": 0.,
    }
    kinetic = (np.eye(6) - .5 * np.outer(TRACE, TRACE)) / INERTIA
    smallest = np.inf
    low_sum = None
    for wave in offsets[1:]:
        d = 2 * np.sin(wave / 2)
        d2 = d @ d
        unit = d / np.sqrt(d2)
        frame = torsion_form(UNITS, d)
        # A metric perturbation h is represented by e = 1 + h/2.
        hessian = 4 * INERTIA * torsion_form(SYMMETRIC / 2, d)
        curvature_symbols = np.array([linear_einstein(b, d) for b in SYMMETRIC])
        reference = 2 * INERTIA * np.einsum("aij,bij->ab", SYMMETRIC, curvature_symbols)
        symmetric_gradient = np.array([np.outer(a, unit) + np.outer(unit, a) for a in EYE])
        pure_shift = np.einsum("aij,bij->ab", SYMMETRIC, symmetric_gradient)
        transverse = np.eye(3) - np.outer(unit, unit)
        errors["rotation_null"] = max(errors["rotation_null"],
                                      float(np.max(abs(frame @ ROTATIONS.reshape(3, 9).T))))
        errors["longitudinal_relabel_null"] = max(errors["longitudinal_relabel_null"],
                                                 float(np.max(abs(hessian @ pure_shift @ unit))))
        errors["transverse_relabel_null"] = max(errors["transverse_relabel_null"],
                                               float(np.max(abs(hessian @ pure_shift @ transverse))))
        errors["torsion_vs_einstein_Hessian"] = max(errors["torsion_vs_einstein_Hessian"],
                                                   float(np.max(abs(hessian - reference))))
        curvature = np.einsum("aij,ij->a", SYMMETRIC, d2 * EYE - np.outer(d, d))
        divergence = (SYMMETRIC @ d).T
        errors["clock_and_shift_preservation"] = max(errors["clock_and_shift_preservation"],
            float(np.max(abs(divergence @ hessian))),
            float(np.max(abs(INERTIA * curvature @ kinetic + d @ divergence))),
            float(np.max(abs(curvature @ divergence.T))))
        _, _, orthogonal = np.linalg.svd(np.vstack((curvature / d2, divergence / np.sqrt(d2))))
        tt = orthogonal[4:].T
        physical = (tt.T @ hessian @ tt) / INERTIA
        errors["normalized_tt_squared_dispersion"] = max(errors["normalized_tt_squared_dispersion"],
            float(np.max(abs(np.linalg.eigvalsh(physical) / d2 - 1.))))
        trace_probe = torsion_form(EYE[None, :, :], d)[0, 0]
        errors["conformal_energy_coefficient_plus_two"] = max(
            errors["conformal_energy_coefficient_plus_two"], abs(trace_probe / d2 + 2.))
        if d2 < smallest - 1e-10:
            smallest = d2
            low_sum = float(np.trace(tt.T @ kinetic @ tt) / 4)
    assert max(errors.values()) < 4e-13 and low_sum is not None
    # Do not compress which term in the Hamiltonian was replaced: a derivative
    # momentum kernel loses the finite f-sum as k -> 0.
    return {
        "side": side, "tested_nonzero_modes": side**3 - 1, **errors,
        "two_TT_frequencies_at_lowest_wave": [float(np.sqrt(smallest))] * 2,
        "local_kinetic_lowest_wave_f_sum_per_TT": low_sum,
        "whole_lock_differenced_lowest_wave_f_sum_per_TT": float(smallest / (2 * INERTIA)),
        "whole_lock_differenced_uniform_f_sum": 0.,
        "torsion_uniform_Hessian": 0.,
    }


def lapse_replay():
    # Smooth periodic conformal tetrad in one direction; exact continuum jets.
    x = 2 * np.pi * np.arange(16384) / 16384
    phi, derivative, second = .18 * np.cos(x), -.18 * np.sin(x), -.18 * np.cos(x)
    lapse, lapse_prime = 1 + .23 * np.cos(x + .41), -.23 * np.sin(x + .41)
    density_t = -2 * np.exp(phi) * derivative**2
    density_minus_r = np.exp(phi) * (4 * second + 2 * derivative**2)
    boundary_with_lapse = -4 * np.exp(phi) * derivative * lapse_prime
    target = float(np.mean(lapse * density_minus_r))
    bare = float(np.mean(lapse * density_t))
    fixed = float(np.mean(lapse * density_t + boundary_with_lapse))
    assert abs(fixed - target) < 1e-14 and abs(target - bare) > .015
    assert abs(np.mean(density_t - density_minus_r)) < 1e-14
    return {
        "unweighted_spatial_means_defect": float(abs(np.mean(density_t - density_minus_r))),
        "lapse_weighted_minus_R": target, "lapse_weighted_T": bare,
        "lapse_with_divergence_contribution": fixed,
        "defect_if_lapse_divergence_is_dropped": abs(target - bare),
    }


def loop_holonomy():
    # In a tree gauge, three transports are trivial and the remaining edge
    # represents the observed holonomy around the square.
    angle = .125
    c, s = np.cos(angle), np.sin(angle)
    twist = np.array([[c,-s,0.],[s,c,0.],[0.,0.,1.]])
    chain = np.diff(np.eye(5), axis=0)
    free = chain[:,1:-1]
    rows = []
    for label, point in (("parallel",EYE[2]),("transverse",EYE[0])):
        end = twist@point
        source = chain[:,0,None]*point + chain[:,-1,None]*end
        held = np.linalg.lstsq(free,-source,rcond=None)[0]
        result = float(np.sum((free@held + source)**2))
        reference = float(np.sum((end-point)**2)/4)
        assert abs(reference-result)<1e-15
        rows.append({"held_bank_direction":label, "smallest_squared_neighbor_mismatch":result,
                     "squared_closure_error_over_four":reference})
    return {"rotation_angle":angle, "square":rows}


def momentum_block(bank, charge):
    r = bank.raising
    squared_norm = np.r_[r**2, 0.] + np.r_[0., r**2]
    n = bank.cap - charge + 1
    norm = 1 - 1 / bank.pump
    diagonal = (squared_norm[:n] + squared_norm[charge:]) / (4 * INERTIA * norm)
    off_diagonal = -r[:n - 1] * r[charge:] / (2 * INERTIA * norm)
    return diagonal, off_diagonal


def finite_bank(pump):
    bank = WitnessPair(KAPPA, pump, 0., False, lock=LOCK)
    norm = 1 - 1 / pump
    ladder = bank.raising
    bases = [momentum_block(bank, q) for q in range(bank.cap + 1)]
    grounds = [float(eigh_tridiagonal(diag, off, select="i", select_range=(0, 0),
                                     eigvals_only=True)[0]) for diag, off in bases]
    assert np.argmin(grounds) == 0
    energies, eigenvectors = eigh_tridiagonal(*bases[0], select="i", select_range=(0, 0))
    ground = eigenvectors[:, 0]
    excited, vectors = eigh_tridiagonal(*bases[1])
    midpoint = ladder * (ground[:-1] + ground[1:]) / (4 * KAPPA * np.sqrt(norm))
    gaps = excited - energies[0]
    assert gaps[0] > 0
    weights = 2 * gaps * (vectors.T @ midpoint)**2
    # Uniform product states with the same real two-rung amplitude on both
    # witnesses. The mean difference is zero, whereas its variance changes.
    zero, next_level = ladder[0]**2, ladder[1]**2
    unit_squared_alpha = next_level - 2 * zero
    analytic = (KAPPA**2 * unit_squared_alpha) / (INERTIA * zero)

    def energy_increase(amplitude):
        return float((next_level * amplitude**2 / (1 + amplitude**2)
                - 2 * zero * amplitude**2 / (1 + amplitude**2)**2) / (2 * INERTIA * norm))

    amplitude = 1e-6
    qprime = ladder[0] * amplitude / KAPPA / np.sqrt(norm) / (1 + amplitude**2)
    measured = 2 * energy_increase(amplitude) / qprime**2
    assert abs(analytic - measured) < 2e-9

    # A spatially relative coordinate penalty, formed as a literal operator
    # square between two copies in the same product state, retains the
    # variance of each local coordinate even at a uniform displacement.
    # Here we sum both midpoint components before forming the bond mismatch.
    # Curvature refers to the same unit coefficient as (Q'_x - Q'_y)^2.
    relative_coordinate_variance_curvature = unit_squared_alpha / zero
    return {
        "pump": pump, "target_inertia": INERTIA,
        "coherent_expectation_symbol_uniform_curvature": 0.,
        "literal_onsite_momentum_square_operator_uniform_curvature_in_product_state": float(analytic),
        "literal_operator_finite_difference_curvature": float(measured),
        "unit_relative_coordinate_penalty_uniform_product_variance_curvature":
            float(relative_coordinate_variance_curvature),
        "literal_onsite_momentum_square_lowest_exact_angular_gap": float(gaps[0]),
        "literal_onsite_momentum_square_midpoint_f_sum": float(weights.sum()),
        "literal_ground_pump_depletion_fraction":
            float((2 / pump) * (np.arange(len(ground)) @ ground**2)),
    }


def finite_relative_pair(pump):
    """Two neighboring midpoint banks and the literal squared mismatch."""
    witness = WitnessPair(KAPPA,pump,0.,False)
    norm = 1 - 1 / pump
    side = witness.cap + 1
    ladder = diags(witness.raising, -1, shape=(side,side), format="csr")
    quadratures = ((ladder + ladder.T) / (2 * KAPPA),
                   (ladder - ladder.T) / (2j * KAPPA))

    def on_witness(q, index):
        return kron(kron(eye(side**index),q),eye(side**(3-index)),format="csr")

    midpoint, kinetic = [], None
    for start in (0,2):
        first = [on_witness(q, start) for q in quadratures]
        second = [on_witness(quadratures[0], start+1), -on_witness(quadratures[1], start+1)]
        midpoint.append([(u+v)/(2*np.sqrt(norm)) for u,v in zip(first,second)])
        for u,v in zip(first,second):
            operator = (u-v) * KAPPA / np.sqrt(norm)
            term = (operator @ operator) / (2*INERTIA)
            kinetic = term if kinetic is None else kinetic + term

    relative = [(u-v) for u,v in zip(*midpoint)]
    spatial = INERTIA / 2 * sum(op@op for op in relative)
    states = np.indices((side,)*4).reshape(4,-1)
    charge = states[0]-states[1]+states[2]-states[3]
    neutral = np.flatnonzero(charge==0)
    unit = np.flatnonzero(charge==1)
    detected = {}
    for label, energy in (("uncoupled",kinetic),("relative_mismatch", kinetic+spatial)):
        assert energy.imag.nnz==0 or np.max(abs(energy.imag.data))<1e-14
        h = energy.real.tocsr()
        energy0, psi = eigh(h[neutral][:,neutral].toarray(),subset_by_index=(0,0))
        npq = eigh(h[unit][:,unit].toarray())
        assert npq[0][0] > energy0[0]
        # The conjugate charge sector has the same poles and weights.
        negative = np.flatnonzero(charge==-1)
        control = eigh(h[negative][:,negative].toarray(),eigvals_only=True)
        assert np.max(abs(control-npq[0]))<1e-10
        rows = {}
        for parity in (1,-1):
            readout = (midpoint[0][0]+parity*midpoint[1][0])/np.sqrt(2.)
            seed = npq[1].T @ (readout[unit][:,neutral] @ psi[:,0])
            gaps = npq[0]-energy0[0]
            strengths = 2*gaps*abs(seed)**2
            visible = np.flatnonzero(strengths>1e-10)
            assert len(visible) > 0
            rows["uniform" if parity==1 else "staggered"] = {
                "lowest_visible_gap": float(gaps[visible[0]]),
                "energy_weighted_sum": float(strengths.sum()),
            }
        detected[label] = rows
    return {"pump_per_witness":pump, "Hilbert_dimension": side**4,
            "force_constant_in_relative_term": INERTIA, "arms": detected}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = {
        "curvature_counterterm": 0.,
        "supplied_local_TT_inertia": INERTIA,
        "linear_spatial_torsion_chart": [chart(side) for side in (4, 8, 16)],
        "inhomogeneous_lapse_test": lapse_replay(),
        "relative_bank_with_observed_nonflat_transport": loop_holonomy(),
        "finite_bank_variants": [finite_bank(pump) for pump in (32, 64, 128, 256, 512)],
        "exact_two_neighbor_banks": [finite_relative_pair(pump) for pump in (4,8,12)],
    }
    args.output.write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main()
