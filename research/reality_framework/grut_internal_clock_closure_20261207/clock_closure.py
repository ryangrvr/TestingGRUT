"""Replay the clock constraint, coupled cone, and finite record checks."""

import argparse
import json
from math import log, pi, sqrt, tanh
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.optimize import brentq


def gravity_bracket_witness():
    """Normalized flat torus integrals of the lapse-Hessian terms."""
    x = sp.symbols("x", real=True)
    dimension, a, b, trace_weight = sp.symbols("d a b w")
    lapse_n, lapse_m = sp.S.One, sp.sin(x)
    shift = lapse_n * sp.diff(lapse_m, x) - lapse_m * sp.diff(lapse_n, x)
    hessians = lapse_n * sp.diff(lapse_m, x, 2) - lapse_m * sp.diff(lapse_n, x, 2)
    results = {}
    for label, longitudinal in (("longitudinal", sp.sin(x)), ("transverse", sp.S.Zero)):
        # Both configurations have the same trace. Only p^11 has a divergence.
        trace = sp.sin(x)
        kinetic_trace = 1 - (dimension - 1) * trace_weight
        canonical = 2 * a * b * (longitudinal - kinetic_trace * trace) * hessians
        relabeling = -2 * a * b * shift * sp.diff(longitudinal, x)
        normalized = [
            sp.factor(sp.integrate(term, (x, 0, 2 * sp.pi)) / (2 * sp.pi))
            for term in (canonical, relabeling)
        ]
        results[label] = normalized + [sp.factor(normalized[0] - normalized[1])]
    return results


def matter_clock_witness():
    mixing = sp.Rational(2, 5)
    kinetic = sp.Matrix([[1, mixing], [mixing, 1]])
    calibrated_gradient = kinetic.inv()
    return kinetic, calibrated_gradient, kinetic * calibrated_gradient, kinetic * sp.eye(2)


def covariant_matter_bracket_residual():
    """Check the Legendre identity for arbitrary derivatives of P(X_theta,X_chi,Y)."""
    pt, pc, py = sp.symbols("P_theta P_chi P_Y")
    kinetics = sp.Matrix([[pt, py], [py, pc]])
    velocity = sp.Matrix(sp.symbols("v_theta v_chi"))
    gradient = sp.Matrix(sp.symbols("s_theta s_chi"))
    momentum = kinetics * velocity
    return sp.simplify(velocity.dot(kinetics * gradient) - momentum.dot(gradient))


def ricci_tensor(metric, coordinates):
    """Compute Ricci directly from the metric and its Levi-Civita connection."""
    size = len(coordinates)
    inverse = metric.inv()
    connection = [[[sp.simplify(sum(
        inverse[a, d] * (
            sp.diff(metric[d, c], coordinates[b])
            + sp.diff(metric[d, b], coordinates[c])
            - sp.diff(metric[b, c], coordinates[d])
        ) / 2 for d in range(size)
    )) for c in range(size)] for b in range(size)] for a in range(size)]
    return sp.Matrix(size, size, lambda b, c: sp.simplify(sum(
        sp.diff(connection[a][b][c], coordinates[a])
        - sp.diff(connection[a][b][a], coordinates[c])
        + sum(
            connection[a][a][d] * connection[d][b][c]
            - connection[a][c][d] * connection[d][b][a]
            for d in range(size)
        ) for a in range(size)
    )))


def covariant_history():
    t, x, y, z = sp.symbols("t x y z", positive=True)
    r = sp.symbols("r", positive=True)
    coords = (t, x, y, z)
    metric = sp.diag(-1, t**2, t**(2 * r), t**(2 * r))
    theta = sp.sqrt(2 * r) * sp.log(t)
    chi = sp.sqrt(2 * r * (1 - r)) * x
    gradients = [sp.Matrix([sp.diff(field, coord) for coord in coords]) for field in (theta, chi)]
    potential = 2 * r**2 * sp.exp(-2 * theta / sp.sqrt(2 * r))
    inverse = metric.inv()
    volume = t**(1 + 2 * r)
    ricci = ricci_tensor(metric, coords)
    target_ricci = sum((gradient * gradient.T for gradient in gradients), sp.zeros(4)) + potential * metric
    scalar_residuals = []
    for gradient, source in zip(gradients, (-2 * potential / sp.sqrt(2 * r), sp.S.Zero), strict=True):
        current = volume * inverse * gradient
        wave = sum(sp.diff(component, coord) for component, coord in zip(current, coords, strict=True)) / volume
        scalar_residuals.append(sp.simplify(wave - source))

    first, second, cross = sp.symbols("X_theta X_chi Y")
    determinant = first * second - cross**2 / 4
    alternative = 8 * determinant**2 * cross**2
    u, v, unit, fraction = sp.symbols("u v unit fraction")
    parallel = {
        first: unit**2 / 2 + fraction * unit * u,
        second: r**2 / 2 + fraction * r * v,
        cross: unit * r + fraction * (unit * v + r * u),
    }
    parallel_determinant = determinant.subs(parallel, simultaneous=True)
    normalizations = {
        "on_orthogonal_background": [sp.simplify(expr.subs(cross, 0)) for expr in (
            alternative, *(sp.diff(alternative, entry) for entry in (first, second, cross))
        )],
        "parallel_determinant_and_linear_variation": [
            sp.simplify(term.subs(fraction, 0))
            for term in (parallel_determinant, sp.diff(parallel_determinant, fraction))
        ],
    }
    return {
        "ricci_mixed_diagonal": [sp.factor(value) for value in (inverse * ricci).diagonal()],
        "einstein_residual": (ricci - target_ricci).applyfunc(sp.simplify),
        "scalar_residuals": scalar_residuals,
        **normalizations,
    }


def tangent_cone():
    """Differentiate the two-field action at r=1/2, t=1."""
    a, b, step, w, p, q = sp.symbols("a b h omega k_x k_y", real=True)
    xi = sp.Matrix([-w, p, q, 0])
    inverse_metric = sp.diag(-1, 1, 1, 1)
    theta = sp.Matrix([1, 0, 0, 0]) + step * a * xi
    chi = sp.Matrix([0, sp.sqrt(2) / 2, 0, 0]) + step * b * xi
    xx = -(theta.T * inverse_metric * theta)[0] / 2
    yy = -(chi.T * inverse_metric * chi)[0] / 2
    xy = -(theta.T * inverse_metric * chi)[0]
    determinant = xx * yy - xy**2 / 4
    action = xx + yy + 8 * determinant**2 * xy**2
    quadratic = sp.expand(sp.diff(action, step, 2).subs(step, 0) / 2)
    matrix = sp.hessian(quadratic, (a, b)).applyfunc(sp.simplify)
    characteristic = matrix.det().factor()
    speed_squared = sp.symbols("c_squared")
    transverse = characteristic.subs({p: 0, q: 1}).expand().subs(w**2, speed_squared)
    longitudinal = characteristic.subs({p: 1, q: 0}).expand().subs(w**2, speed_squared)
    return {
        "principal_matrix": matrix,
        "characteristic_polynomial": characteristic,
        "transverse_speeds_squared": sorted(sp.solve(transverse, speed_squared)),
        "longitudinal_speeds_squared": sorted(sp.solve(longitudinal, speed_squared)),
        "time_kinetic": matrix.subs({w: 1, p: 0, q: 0}),
        "longitudinal_spatial_stiffness": -matrix.subs({w: 0, p: 1, q: 0}),
    }


def signal_arrivals():
    """Eikonal transport between two comoving positions on the exact history."""
    receiver_position = log(2)

    def coordinate_speed(t):
        strength = t**-10 / 4
        return sqrt((1 - strength / 2) / (1 + strength)) / t

    def distance(t):
        return quad(coordinate_speed, 1, t, epsabs=1e-13, epsrel=1e-13)[0]

    arrival = brentq(lambda t: distance(t) - receiver_position, 2, 3, xtol=1e-13)
    return {
        "emission_proper_time": 1.0,
        "receiver_comoving_position": receiver_position,
        "metric_arrival_proper_time": 2.0,
        "modified_scalar_arrival_proper_time": arrival,
        "proper_time_delay": arrival - 2,
    }


def periodic_derivative(values, step):
    return (np.roll(values, -1) - np.roll(values, 1)) / (2 * step)


def lattice_relabeling(samples):
    """Finite canonical scalar bracket and its proposed relabeling density."""
    step = 2 * pi / samples
    x = step * np.arange(samples)
    n = 1 + 0.2 * np.sin(x)
    m = np.sin(2 * x) + 0.1 * np.cos(x)
    field = np.sin(3 * x) + 0.2 * np.cos(x)
    momentum = 1.3 + 0.1 * np.cos(x)
    gradient = periodic_derivative(field, step)
    bracket = momentum * (
        n * periodic_derivative(m * gradient, step)
        - m * periodic_derivative(n * gradient, step)
    )
    shift = n * periodic_derivative(m, step) - m * periodic_derivative(n, step)
    relabeling = momentum * shift * gradient
    # Independent finite-dimensional canonical-gradient contraction.
    grad_n_field = -step * periodic_derivative(n * gradient, step)
    grad_m_field = -step * periodic_derivative(m * gradient, step)
    direct = grad_n_field @ (m * momentum) - (n * momentum) @ grad_m_field

    sharp_record = np.ones(samples)
    sharp_record[1] = -1
    derivative = periodic_derivative(sharp_record, step)
    defect = periodic_derivative(sharp_record**2, step) - 2 * sharp_record * derivative
    return {
        "samples": samples,
        "smooth_bracket_density_rms_defect": float(np.sqrt(np.mean((bracket - relabeling)**2))),
        "direct_canonical_bracket_error": float(abs(step * np.sum(bracket) - direct)),
        "sharp_record_normalized_product_defect": float(step * np.max(np.abs(defect))),
    }


def quantum_relabeling(size, operation_time):
    """Finite positive discrete-series representation and its accessible-state error."""
    weights = np.arange(1, size, dtype=float)
    lowering = np.diag(weights, 1)
    raising = lowering.T
    translation = np.diag(np.arange(size, dtype=float) + 0.5)
    closure = lowering @ raising - raising @ lowering - 2 * translation
    step_error = translation @ lowering - lowering @ translation + lowering
    vacuum = np.eye(size)[:, 0]
    finite_state = expm(operation_time * (raising - lowering) / 2) @ vacuum
    ratio = tanh(operation_time / 2)
    projected_exact_state = sqrt(1 - ratio**2) * ratio**np.arange(size)
    projected_error = np.linalg.norm(finite_state - projected_exact_state)
    tail = ratio**size
    joint_error = sqrt(projected_error**2 + tail**2)
    return {
        "size": size,
        "operation_time": operation_time,
        "full_top_level_closure_defect": float(closure[-1, -1]),
        "restricted_closure_defect": float(np.linalg.norm(closure[:-1, :-1])),
        "translation_lowering_bracket_defect": float(np.linalg.norm(step_error)),
        "state_vector_error": joint_error,
        "state_vector_error_bound": (1 + size * operation_time / 2) * tail,
        "infinite_state_tail_probability": tail**2,
    }


def exact(value):
    if isinstance(value, sp.MatrixBase):
        return [[str(entry) for entry in row] for row in value.tolist()]
    if isinstance(value, (tuple, list)):
        return [exact(entry) for entry in value]
    if isinstance(value, dict):
        return {key: exact(entry) for key, entry in value.items()}
    return str(value)


def run():
    kin, grad, matched, unmatched = matter_clock_witness()
    return {
        "gravity_bracket_order": ["canonical", "relabeling_with_factor_ab", "difference"],
        "gravity_brackets": exact(gravity_bracket_witness()),
        "matter_clock_brackets": exact({
            "kinetic": kin,
            "matched_gradient": grad,
            "kinetic_times_matched_gradient": matched,
            "kinetic_times_unit_gradient": unmatched,
            "unit_gradient_speeds_squared": sorted(unmatched.eigenvals()),
            "covariant_nonlinear_matter_bracket_residual": covariant_matter_bracket_residual(),
        }),
        "coupled_history": exact(covariant_history()),
        "coupled_history_parameters": {"r": 0.5, "eta": 8, "test_time": 1},
        "characteristics": exact(tangent_cone()),
        "signal_arrivals": signal_arrivals(),
        "finite_records": [lattice_relabeling(samples) for samples in (32, 64, 128, 256, 512)],
        "quantum_relabeling": [quantum_relabeling(size, 2) for size in (4, 8, 16, 32)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(result, encoding="utf-8")
    else:
        print(result, end="")
