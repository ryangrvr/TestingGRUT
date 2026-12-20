"""Independent variations and response checks outside the initial comparison."""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from model import (
    AVAILABILITY, DEFAULT as P, FIELD_COUNT, ORGANIZATION, STF,
    availability, constitutive_coefficients, isotropic_energy,
    lagrangian, order_minimum_squared, tensor_matrix,
)


ROOT = Path(__file__).resolve().parent


def boosted_probe():
    drift = .3
    gamma = 1 / np.sqrt(1 - drift**2)
    fields = np.zeros(FIELD_COUNT)
    fields[AVAILABILITY] = P.availability_center
    fields[ORGANIZATION] = .7
    gradients = np.zeros((FIELD_COUNT, 3))
    gradients[:3] = np.diag([gamma, 1., 1.])
    velocities = np.zeros(FIELD_COUNT)
    velocities[0] = -gamma * drift
    metric = np.eye(3)
    reference = lagrangian(fields, gradients, velocities, metric)

    def disturbance(omega, wave_number):
        d = gradients.copy()
        y = velocities.copy()
        y[5] = -omega
        d[5, 0] = wave_number
        return lagrangian(fields, d, y, metric) - reference

    coefficient_time = disturbance(1, 0)
    coefficient_space = disturbance(0, 1)
    cross = disturbance(1, 1) - coefficient_time - coefficient_space
    measured = np.sort(np.roots([coefficient_time, cross, coefficient_space]))
    speed = np.sqrt(availability(P.availability_center))
    expected = np.array([(drift - speed) / (1 - drift * speed),
                         (drift + speed) / (1 + drift * speed)])
    fields[6] = .1
    mass_term = lagrangian(fields, gradients, velocities, metric) - reference
    gap = -mass_term / .1**2 / coefficient_time
    expected_gap = (1 - drift**2) / (1 - speed**2 * drift**2)
    assert np.max(abs(measured - expected)) < 1e-10
    assert abs(gap - expected_gap) < 1e-10
    return {"drift": drift, "measured_speeds": measured.tolist(),
            "predicted_speeds": expected.tolist(), "measured_gap_squared": float(gap),
            "predicted_gap_squared": float(expected_gap)}


def tensor_second_variation():
    b = .25
    order = np.sqrt(order_minimum_squared(b))
    _, _, _, inertia = constitutive_coefficients(b, order)
    fields = np.zeros(FIELD_COUNT)
    fields[ORGANIZATION] = order
    fields[AVAILABILITY] = P.availability_center
    gradients = np.zeros((FIELD_COUNT, 3))
    gradients[:3] = b**(1/3) * np.eye(3)
    velocities = np.zeros(FIELD_COUNT)

    def potential(canonical_gamma, canonical_record):
        gamma = canonical_gamma * 2 / P.planck_mass
        material = fields.copy()
        material[7] = canonical_record / np.sqrt(inertia)
        inverse = np.diag(np.exp(-gamma * np.diag(STF[0])))
        return -lagrangian(material, gradients, velocities, inverse)

    step = 1e-4
    base = potential(0, 0)
    matter_hessian = np.zeros((2, 2))
    matter_hessian[0, 0] = (potential(step, 0) + potential(-step, 0) - 2 * base) / step**2
    matter_hessian[1, 1] = (potential(0, step) + potential(0, -step) - 2 * base) / step**2
    matter_hessian[1, 0] = matter_hessian[0, 1] = (
        potential(step, step) - potential(step, -step)
        - potential(-step, step) + potential(-step, -step)
    ) / (4 * step**2)
    predicted = tensor_matrix(b, order, 0.)
    relative = np.max(abs(matter_hessian - predicted) / abs(predicted))
    assert relative < 2e-5
    return {"direct_action_hessian": matter_hessian.tolist(),
            "predicted_matrix": predicted.tolist(), "maximum_relative_error": float(relative)}


def seed_modes():
    wave_numbers = np.array([0., 1., 3., 6.])
    log_scale = np.linspace(np.log(.8), np.log(1.8), 601)

    def background(log_a):
        density = np.exp(-3 * log_a)
        hubble = np.sqrt(isotropic_energy(density, 0.) / (3 * P.planck_mass**2))
        omega_squared = (wave_numbers**2 * np.exp(-2 * log_a)[..., None]
                         - P.order_scale**2 * order_minimum_squared(density)[..., None])
        return hubble, omega_squared

    def derivative(log_a, state):
        amplitude, rate = state.reshape(2, -1)
        h, omega_squared = background(np.asarray(log_a))
        return np.r_[rate, -3 * h * rate - omega_squared * amplitude] / h

    # The mode equation is linear, so integrate each amplitude in units of its
    # infinitesimal initial seed. The physical seed can be arbitrarily small.
    solution = solve_ivp(derivative, (log_scale[0], log_scale[-1]),
                         np.r_[np.ones(len(wave_numbers)), np.zeros(len(wave_numbers))],
                         t_eval=log_scale, method="DOP853", rtol=1e-11, atol=1e-12)
    assert solution.success
    _, squared_frequencies = background(log_scale)
    minimum = squared_frequencies.min(axis=0)
    amplitude = solution.y[:len(wave_numbers)]
    maxima = np.max(abs(amplitude), axis=1)
    assert np.max(maxima) > 10 and minimum[-1] > 0 and maxima[-1] < 2
    return [{"comoving_k": float(k), "minimum_frequency_squared": float(freq),
             "maximum_relative_amplitude": float(peak), "final_relative_amplitude": float(last)}
            for k, freq, peak, last in zip(wave_numbers, minimum, maxima, amplitude[:, -1])]


def record_transport():
    length, n = 80., 2048
    dx = length / n
    points = dx * np.arange(n) - length / 2
    wave_numbers = 2 * np.pi * np.fft.rfftfreq(n, d=dx)
    initial_velocity = np.exp(-points**2 / 2) * np.cos(8 * points)
    freq = np.sqrt(P.record_gap**2 + P.record_speed_squared * wave_numbers**2)
    spectrum = np.fft.rfft(initial_velocity)
    core = abs(points) <= 3

    def profile_at(t):
        record = spectrum * np.sin(freq * t) / freq
        record_rate = np.fft.irfft(spectrum * np.cos(freq * t), n=n)
        displacement = np.fft.irfft(record, n=n)
        gradient = np.fft.irfft(1j * wave_numbers * record, n=n)
        energy_density = (record_rate**2 + P.record_gap**2 * displacement**2
                          + P.record_speed_squared * gradient**2) / 2
        return float(dx * np.sum(energy_density)), float(dx * np.sum(energy_density[core]))

    initial, initial_core = profile_at(0.)
    final, final_core = profile_at(24.)
    assert abs(final / initial - 1) < 1e-10
    assert final_core / initial_core < .01
    return {"section_length": length, "grid_points": n, "time": 24.,
            "initial_core_fraction": initial_core / initial,
            "final_core_fraction": final_core / final,
            "relative_global_energy_error": abs(final / initial - 1)}


def run():
    result = {
        "followup_sha256": hashlib.sha256((ROOT / "FOLLOWUP.md").read_bytes()).hexdigest(),
        "boosted_probe": boosted_probe(),
        "tensor_action_variation": tensor_second_variation(),
        "seed_modes": seed_modes(),
        "record_transport": record_transport(),
    }
    text = json.dumps(result, indent=2) + "\n"
    (ROOT / "followup_results.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    run()
