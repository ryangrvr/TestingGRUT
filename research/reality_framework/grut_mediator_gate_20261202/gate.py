"""Check the open-path Weyl phase and calibration margin for a geometric gate."""

import argparse
from itertools import product
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

TOLERANCE = 1e-10
SEED = 20261202
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
I = np.eye(2, dtype=complex)
BRANCHES = tuple(product((0, 1), repeat=2))


def symplectic(x, y):
    return x[0] * y[1] - x[1] * y[0]


def phase_product(branches):
    return branches[1, 1] * branches[0, 0] / (branches[1, 0] * branches[0, 1])


def variance_norm(f, squeeze):
    return float(np.hypot(squeeze * f[0], f[1] / squeeze) / sqrt(2))


def branch_weyl(increments):
    f = np.zeros(2)
    phase = 0.
    for displacement in increments:
        phase += symplectic(f, displacement) / 2
        f += displacement
    return f, phase


def analyse_schedule(arm_a, arm_b, squeeze):
    branch_data = {(a, b): branch_weyl(a * arm_a + b * arm_b) for a, b in BRANCHES}
    b_a = sum(variance_norm(increment, squeeze) for increment in arm_a)
    b_b = sum(variance_norm(increment, squeeze) for increment in arm_b)
    endpoint_a, endpoint_b = branch_data[1, 0][0], branch_data[0, 1][0]
    r_a, r_b = variance_norm(endpoint_a, squeeze), variance_norm(endpoint_b, squeeze)
    mixed = branch_data[1, 1][1] - branch_data[1, 0][1] - branch_data[0, 1][1]
    cumulative_a = np.vstack((np.zeros(2), np.cumsum(arm_a, axis=0)))
    area = sum(symplectic((start_a + end_a) / 2, step_b)
               for start_a, end_a, step_b in zip(cumulative_a[:-1], cumulative_a[1:], arm_b, strict=True))
    cross_boundary = symplectic(endpoint_a, endpoint_b) / 2
    identity_residual = abs(mixed - (area - cross_boundary))
    assert identity_residual < TOLERANCE

    centered_gaussian_coherences = {
        branch: np.exp(1j * phase - variance_norm(endpoint, squeeze)**2 / 2)
        for branch, (endpoint, phase) in branch_data.items()
    }
    observed = np.angle(phase_product(centered_gaussian_coherences))
    phase_readout_residual = abs(float(np.angle(np.exp(1j * (observed - mixed)))))
    assert phase_readout_residual < TOLERANCE

    closed_a, closed_b = np.vstack((arm_a, -endpoint_a)), np.vstack((arm_b, -endpoint_b))
    closed_phases = {(a, b): branch_weyl(a * closed_a + b * closed_b)[1] for a, b in BRANCHES}
    closure_residual = max(abs(phase - closed_phases[branch])
                           for branch, (_, phase) in branch_data.items())
    assert closure_residual < TOLERANCE

    bound = (b_a + r_a) * (b_b + r_b) / 2
    assert abs(mixed) <= bound + TOLERANCE
    assert abs(mixed) <= b_a * b_b + TOLERANCE
    return {"mixed_phase": mixed, "budgets": [b_a, b_b], "endpoints": [r_a, r_b],
            "bare_closed_loop_bound": b_a * b_b / 2, "adjusted_bound": bound,
            "phase_over_adjusted_bound": abs(mixed) / bound,
            "open_phase_identity_residual": identity_residual,
            "fringe_phase_residual": phase_readout_residual,
            "radial_closure_residual": closure_residual}


def two_open_pulses():
    arm_a = np.array([[0.7, 0.], [0., 0.]])
    arm_b = np.array([[0., 0.], [0., 1.3]])
    record = analyse_schedule(arm_a, arm_b, 1.)
    phase = record["mixed_phase"]
    assert abs(phase - 0.455) < TOLERANCE
    assert phase > record["bare_closed_loop_bound"]
    assert abs(phase - np.prod(record["budgets"])) < TOLERANCE
    prediction = {
        (a, b): np.exp(0.5j * a * b * 0.7 * 1.3 - ((a * 0.7)**2 + (b * 1.3)**2) / 4)
        for a, b in BRANCHES
    }
    fock_checks = []
    for cutoff in (24, 48):
        annihilation = np.diag(np.sqrt(np.arange(1, cutoff, dtype=float)), 1)
        q = (annihilation + annihilation.T) / sqrt(2)
        p = (annihilation - annihilation.T) / (1j * sqrt(2))
        ua = expm(-0.7j * q)
        ub = expm(-1.3j * p)
        measured = {(0, 0): 1., (1, 0): ua[0, 0], (0, 1): ub[0, 0],
                    (1, 1): (ub @ ua)[0, 0]}
        error = max(abs(measured[branch] - prediction[branch]) for branch in BRANCHES)
        assert error < TOLERANCE
        fock_checks.append({"cutoff": cutoff, "max_complex_overlap_difference": float(error)})
    return {**record, "universal_open_bound": float(np.prod(record["budgets"])),
            "truncated_fock_checks": fock_checks}


def qubit_bus():
    # The original qubit preparation is the positive Bloch state of this axis.
    rho = (I + (X - Y + Z) / sqrt(3)) / 2
    accumulated = {bits: I.copy() for bits in BRANCHES}
    budgets = [0., 0.]
    area = pi / 4
    for arm, sign, pauli in ((1, -1, Y), (0, -1, X), (1, 1, Y), (0, 1, X)):
        rotation = cos(area) * I - 1j * sign * sin(area) * pauli
        active_uncertainties = []
        for bits in BRANCHES:
            if bits[arm]:
                state = accumulated[bits]
                mean = np.trace(rho @ state.conj().T @ pauli @ state).real
                active_uncertainties.append(sqrt(max(0., 1 - mean**2)))
                accumulated[bits] = rotation @ state
        budgets[arm] += area * max(active_uncertainties)
    amplitudes = {bits: np.trace(rho @ propagator) for bits, propagator in accumulated.items()}
    reset_error = max(1 - abs(amp) for amp in amplitudes.values())
    phase = abs(float(np.angle(phase_product(amplitudes))))
    assert reset_error < TOLERANCE and abs(phase - pi / 3) < TOLERANCE
    assert max(abs(b - pi / sqrt(6)) for b in budgets) < TOLERANCE
    bare_bound = budgets[0] * budgets[1] / 2
    assert phase > bare_bound
    adjusted_bound = bare_bound * (1 + 0.05 + 0.02)**2
    remaining_margin = phase - 0.03 - adjusted_bound
    return {"controlled_phase_abs": phase, "budgets": budgets,
            "ray_nonreturn_error": reset_error, "same_budget_linear_bound": bare_bound,
            "bare_margin_radians": phase - bare_bound,
            "illustrative_adjusted_bound": adjusted_bound,
            "illustrative_margin_before_other_systematics_radians": remaining_margin}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    a = [[0.7, 0], [0, 0], [-0.7, 0], [0, 0]]
    b = [[0, 0], [0, 1.3], [0, 0], [0, -1.3]]
    rectangle = analyse_schedule(np.array(a), np.array(b), 1.)
    assert abs(rectangle["mixed_phase"] - 0.91) < TOLERANCE
    assert abs(rectangle["adjusted_bound"] - 0.91) < TOLERANCE

    # Deliberately stop short of both closures and include a simultaneous move.
    a_open = np.array([[0.7, 0], [0.12, 0], [-0.58, 0], [0, 0]])
    b_open = np.array([[0, 0], [0, 1.3], [0, 0.04], [0, -1.1]])
    asymmetric = analyse_schedule(a_open, b_open, 1.)
    rng = np.random.default_rng(SEED)
    schedules = rng.normal(scale=0.25, size=(128, 2, 12, 2))
    envelopes = []
    fields = (
        "phase_over_adjusted_bound", "open_phase_identity_residual",
        "fringe_phase_residual", "radial_closure_residual",
    )
    for s in (1., 1.6, 0.7):
        records = [analyse_schedule(a, b, s) for a, b in schedules]
        maxima = {"max_" + field: max(row[field] for row in records) for field in fields}
        envelopes.append({"squeeze": s, "samples": len(records), **maxima})
    data = {"closed_rectangle": rectangle, "asymmetric_open": asymmetric,
            "open_path_checks": envelopes, "seed": SEED, "matched_qubit": qubit_bus(),
            "two_open_pulse_diagnostic": two_open_pulses()}
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
