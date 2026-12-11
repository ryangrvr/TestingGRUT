"""Clock-free response ratios and an autonomous quantum bond experiment."""

import argparse
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.special import roots_hermite


FIELD_MASS = 0.5
BOND_MASS = 2.0
BOND_RANGE = 0.25
TRIANGLE_KAPPA = 2 + FIELD_MASS**2
TRIANGLE_D = 3 + FIELD_MASS**2


def stiffness(size, edges, mass):
    operator = mass**2 * np.eye(size)
    for left, right, weight in edges:
        operator[left, left] += weight
        operator[right, right] += weight
        operator[left, right] -= weight
        operator[right, left] -= weight
    return operator


def quadratic_parts(geometry, fraction, normalization):
    kinetic = (1 - fraction) * np.eye(len(geometry)) + fraction * geometry / normalization
    return kinetic, geometry @ kinetic


def ground_covariances(kinetic, potential):
    """Independent normal-mode diagonalization for general positive quadratic forms."""
    eigenvalues, basis = eigh(kinetic)
    half = (basis * np.sqrt(eigenvalues)) @ basis.T
    inverse_half = (basis / np.sqrt(eigenvalues)) @ basis.T
    squared, transform = eigh(half @ potential @ half)
    frequencies = np.sqrt(squared)
    x_modes = half @ transform
    p_modes = inverse_half @ transform
    position = (x_modes / (2 * frequencies)) @ x_modes.T
    momentum = (p_modes * (frequencies / 2)) @ p_modes.T
    return position, momentum, frequencies


def recover_kinetic(ratios):
    """Recover a symmetric kinetic matrix up to one unit for a connected record set."""
    count = len(ratios)
    weights = np.zeros(count)
    weights[0] = 1
    pending = [0]
    for origin in pending:
        for destination in np.flatnonzero(ratios[:, origin]):
            if destination == origin:
                continue
            forward = ratios[destination, origin]
            reverse = ratios[origin, destination]
            if forward * reverse <= 0:
                raise ValueError("The two reciprocal records disagree on support or sign")
            inferred = weights[origin] * forward / reverse
            if weights[destination] == 0:
                weights[destination] = inferred
                pending.append(destination)
            elif not np.isclose(weights[destination], inferred, atol=1e-12, rtol=1e-12):
                raise ValueError("No consistent relative calibration around the cycle")
    if len(pending) != count:
        raise ValueError("The response record is disconnected")
    kinetic = ratios * weights
    if not np.allclose(kinetic, kinetic.T, atol=1e-12, rtol=1e-12):
        raise ValueError("The reconstructed inertia is not symmetric")
    if eigh(kinetic, eigvals_only=True)[0] <= 0:
        raise ValueError("The symmetric inertia is not positive")
    return kinetic


def geometry_calibration():
    # The weighted graph is supplied to the generator. Recovery uses covariance
    # in a scrambled record basis with no coordinates or edge list supplied.
    edges = [(0, 1, 1), (1, 2, 0.8), (2, 3, 1.2), (3, 4, 1), (4, 0, 0.6), (2, 4, 0.4)]
    geometry = stiffness(5, edges, FIELD_MASS)
    order = [3, 0, 4, 2, 1]
    geometry = geometry[np.ix_(order, order)]
    kinetic_a, potential_a = quadratic_parts(geometry, 0, TRIANGLE_KAPPA)
    kinetic_b, potential_b = quadratic_parts(geometry, 1, TRIANGLE_KAPPA)
    x_a, p_a, freq_a = ground_covariances(kinetic_a, potential_a)
    x_b, p_b, freq_b = ground_covariances(kinetic_b, potential_b)
    reconstructed = 4 * p_b @ p_b

    ratios = kinetic_b / np.diag(kinetic_b)
    kinetic_reconstruction = recover_kinetic(ratios)
    # Independent record units and kick amplitudes cancel column by column.
    slopes = kinetic_b * np.array([0.17, 2.1, 7, 0.9, 0.42])
    rescaled_reconstruction = recover_kinetic(slopes / np.diag(slopes))
    return {
        "maximum_common_position_covariance_error": float(np.max(abs(x_a - x_b))),
        "maximum_common_momentum_covariance_error": float(np.max(abs(p_a - p_b))),
        "maximum_graph_operator_reconstruction_error": float(np.max(abs(reconstructed - geometry))),
        "recovered_edges": int(np.count_nonzero(np.triu(reconstructed < -1e-10, 1))),
        "kinetic_up_to_one_unit_reconstruction_error": float(np.max(abs(
            kinetic_reconstruction - kinetic_b / kinetic_b[0, 0]
        ))),
        "independent_record_unit_control_error": float(np.max(abs(
            kinetic_reconstruction - rescaled_reconstruction
        ))),
        "maximum_frequency_difference": float(np.max(abs(freq_a - freq_b))),
    }


def ring_sequence():
    results = []
    for sites in (32, 128, 512, 2048):
        mass = sites**-2
        eigenvalues = 4 * np.sin(pi * np.arange(sites) / sites)**2
        w = np.sqrt(mass**2 + eigenvalues)
        normalization = 2 + mass**2
        bond_force_a = -np.mean(eigenvalues / w) / 4
        bond_force_b = -3 * np.mean(eigenvalues * w) / (4 * normalization)
        results.append({
            "sites": sites,
            "regulator_mass": mass,
            "frequency_ratio_mode_two_to_one_A": float(w[2] / w[1]),
            "frequency_ratio_mode_two_to_one_B": float((w[2] / w[1])**3),
            "vacuum_bond_force_A": float(bond_force_a),
            "vacuum_bond_force_B": float(bond_force_b),
            "bond_force_ratio_B_to_A": float(bond_force_b / bond_force_a),
            "on_site_impulse_A": 1.0,
            "on_site_impulse_B": float(np.mean(w**2 / normalization)),
        })
    return results


def restricted_covariance():
    # Momentum covariance on the infinite acoustic chain. Its zero mode is
    # irrelevant for these entries. Only the accessible block is multiplied.
    results = []
    for radius in (2, 4, 8, 16, 32):
        labels = np.arange(-radius, radius + 2)
        separation = labels[:, None] - labels
        twice_momentum_covariance = 4 / (pi * (1 - 4 * separation**2))
        local_product = twice_momentum_covariance @ twice_momentum_covariance
        target = local_product[radius:radius + 2, radius:radius + 2]
        results.append({
            "radius": radius,
            "neighbor_geometry_estimate": float(target[0, 1]),
            "maximum_two_site_geometry_error": float(np.max(abs(target - [[2, -1], [-1, 2]]))),
            "analytic_tail_bound": 32 / (27 * pi**2 * radius**3),
        })
    return results


def pointer_averages(mean=0.0):
    nodes, weights = roots_hermite(80)
    tangent = np.tanh(mean + nodes / sqrt(BOND_MASS))
    return float(weights @ tangent / sqrt(pi)), float(weights @ (1 - tangent**2) / sqrt(pi))


def matter_calibration(readings):
    origin_slope = readings[0]["relative_position_slope"]
    inferred_fraction = -TRIANGLE_KAPPA * origin_slope
    calibration, held_out = readings[1:]
    displaced_slope = calibration["relative_position_slope"]
    coupling = (
        (origin_slope - displaced_slope) / (calibration["tangent_record"] * (1 + displaced_slope))
    )
    inferred_coupling = 2 * (coupling - inferred_fraction * BOND_RANGE / TRIANGLE_KAPPA)
    held_out_prediction = (
        (origin_slope - coupling * held_out["tangent_record"])
        / (1 + coupling * held_out["tangent_record"])
    )
    frequency_gradient = (
        (1 - inferred_fraction) * BOND_RANGE / sqrt(TRIANGLE_D)
        + 3 * inferred_fraction * BOND_RANGE * sqrt(TRIANGLE_D) / TRIANGLE_KAPPA
        + inferred_coupling * sqrt(TRIANGLE_D)
    )
    _, mean_sech_squared = pointer_averages()
    return {
        "relative_impulse_readings": readings,
        "inferred_fraction": inferred_fraction,
        "inferred_extra_coupling": inferred_coupling,
        "held_out_positive_offset_impulse_prediction": held_out_prediction,
        "held_out_positive_offset_impulse_error": (
            held_out_prediction - held_out["relative_position_slope"]
        ),
        "predicted_frequency_gradient_at_center": frequency_gradient,
        "predicted_difference_in_bond_acceleration_one_quantum_minus_vacuum": (
            -frequency_gradient * mean_sech_squared / BOND_MASS
        ),
    }


def oscillator_operators(count, mass, frequency):
    # Include one extra level when projecting the quadratic operators.
    lower = np.diag(np.sqrt(np.arange(1, count + 1)), 1)
    position = (lower + lower.T) / sqrt(2 * mass * frequency)
    imaginary_momentum = (lower.T - lower) * sqrt(mass * frequency / 2)
    block = np.s_[:count, :count]
    return position[block], (position @ position)[block], -(imaginary_momentum @ imaginary_momentum)[block]


def triangle_operators(fraction, extra_coupling, pointer_levels, field_levels, bare_bias=0.0):
    # In the triangle the varied bond couples to one exact normal mode. All
    # other modes contribute only a common phase independent of the bond.
    pointer, _, _ = oscillator_operators(pointer_levels, BOND_MASS, 1)
    field, x_squared, p_squared = oscillator_operators(field_levels, 1, sqrt(TRIANGLE_D))
    values, modes = eigh(pointer)
    tangent = np.tanh(values)
    changed_geometry = TRIANGLE_D + 2 * BOND_RANGE * tangent
    kinetic = 1 - fraction + fraction * changed_geometry / TRIANGLE_KAPPA + extra_coupling * tangent
    field_inertia = (modes * kinetic) @ modes.T
    field_potential = (modes * (kinetic * changed_geometry)) @ modes.T
    tangent_operator = (modes * tangent) @ modes.T
    pointer_energy = np.diag(np.arange(pointer_levels) + 0.5) + bare_bias * tangent_operator
    hamiltonian = (
        np.kron(pointer_energy, np.eye(field_levels))
        + (np.kron(field_inertia, p_squared) + np.kron(field_potential, x_squared)) / 2
    )
    return hamiltonian, pointer, field, tangent_operator


def impulse_records(fraction, extra_coupling):
    # Compare two simultaneous position readings after the same local momentum
    # kick. The two spectator triangle modes evolve independently of the bond.
    pointer_levels, field_levels = 22, 12
    hamiltonian, pointer, field, tangent = triangle_operators(
        fraction, extra_coupling, pointer_levels, field_levels
    )
    field_observable = np.kron(np.eye(pointer_levels), field)
    field_values, field_modes = eigh(field)
    kick = 0.2
    kicked_field = field_modes @ (np.exp(1j * kick * field_values / sqrt(2)) * field_modes[0, :])
    common_kinetic = 1 - fraction + fraction * FIELD_MASS**2 / TRIANGLE_KAPPA
    other_kinetic = 1 - fraction + fraction * TRIANGLE_D / TRIANGLE_KAPPA
    spectator_slope = kick * (common_kinetic / 3 + other_kinetic / 6)
    readings = []
    for mean in (0.0, -0.25, 0.25):
        displacement = mean * sqrt(BOND_MASS / 2)
        pointer_state = np.empty(pointer_levels)
        pointer_state[0] = np.exp(-displacement**2 / 2)
        for level in range(1, pointer_levels):
            pointer_state[level] = pointer_state[level - 1] * displacement / sqrt(level)
        state = np.kron(pointer_state, kicked_field)
        active_slope = 2 * np.vdot(field_observable @ state, hamiltonian @ state).imag / sqrt(2)
        readings.append({
            "mean_pointer_record": float(pointer_state @ pointer @ pointer_state),
            "tangent_record": float(pointer_state @ tangent @ pointer_state),
            "relative_position_slope": (spectator_slope - active_slope) / (spectator_slope + active_slope),
        })
    return readings


def autonomous_triangle(fraction, extra_coupling, pointer_levels, field_levels, bare_bias=0.0):
    hamiltonian, pointer, _, _ = triangle_operators(
        fraction, extra_coupling, pointer_levels, field_levels, bare_bias
    )
    observable = np.kron(pointer, np.eye(field_levels))
    eigenvalues, state_modes = eigh(hamiltonian)

    acceleration = []
    curves = []
    times = np.array([0.05, 0.125, 0.25, 0.5, 1])
    for excitation in (0, 1):
        initial = np.zeros(pointer_levels * field_levels)
        initial[excitation] = 1
        first_derivative = hamiltonian @ initial
        acceleration.append(float(2 * (
            first_derivative @ observable @ first_derivative
            - (observable @ initial) @ hamiltonian @ first_derivative
        )))
        state = state_modes @ (
            np.exp(-1j * eigenvalues[:, None] * times) * state_modes[excitation, :, None]
        )
        curves.append(np.sum(state.conj() * (observable @ state), axis=0).real)
    difference = curves[1] - curves[0]
    return {
        "pointer_levels": pointer_levels,
        "field_levels": field_levels,
        "vacuum_bond_acceleration_at_preparation": acceleration[0],
        "excited_bond_acceleration_at_preparation": acceleration[1],
        "acceleration_difference": acceleration[1] - acceleration[0],
        "joint_mean_record_curve": [{
            "reference_oscillator_mean_displacement": float(1 - np.cos(t)),
            "vacuum_bond_mean_displacement": float(ground),
            "one_quantum_bond_mean_displacement": float(excited),
            "bond_difference_per_reference_displacement": float(gap / (1 - np.cos(t))),
        } for t, ground, excited, gap in zip(times, curves[0], curves[1], difference, strict=True)],
    }


def run():
    experiments = []
    for label, fraction, extra_coupling in (
        ("A", 0.0, 0.0),
        ("B", 1.0, 0.0),
        ("withheld_baseline", 0.375, 0.0),
        ("withheld_matched_inertia_control", 0.375, 0.25),
    ):
        calibration = matter_calibration(impulse_records(fraction, extra_coupling))
        low = autonomous_triangle(fraction, extra_coupling, 14, 8)
        high = autonomous_triangle(fraction, extra_coupling, 22, 12)
        error = max(
            abs(a[name] - b[name])
            for a, b in zip(low["joint_mean_record_curve"], high["joint_mean_record_curve"], strict=True)
            for name in ("vacuum_bond_mean_displacement", "one_quantum_bond_mean_displacement")
        )
        experiments.append({
            "case": label,
            "ground_state_family": "common",
            "fraction": fraction,
            "extra_coupling": extra_coupling,
            "calibration": calibration,
            "autonomous_replay": high,
            "maximum_bond_mean_cutoff_difference": error,
        })
    baseline = experiments[2]["autonomous_replay"]
    bias = 0.3
    shifted = autonomous_triangle(0.375, 0.0, 22, 12, bare_bias=bias)
    return {
        "coordinate_free_graph_calibration": geometry_calibration(),
        "static_record_ambiguity_and_stress": ring_sequence(),
        "geometry_recovery_from_restricted_momentum_records": restricted_covariance(),
        "autonomous_triangle": experiments,
        "geometry_only_force_control": {
            "geometry_only_bias": bias,
            "shift_in_vacuum_acceleration": (
                shifted["vacuum_bond_acceleration_at_preparation"]
                - baseline["vacuum_bond_acceleration_at_preparation"]
            ),
            "shift_in_one_quantum_minus_vacuum_acceleration": (
                shifted["acceleration_difference"] - baseline["acceleration_difference"]
            ),
            "predicted_shift": -bias * pointer_averages()[1] / BOND_MASS,
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    encoded = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded, end="")
