"""Replay the two-field curvature-response benchmark and strain screen."""

from hashlib import sha1
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq

from replay import C, M_SUN_LENGTH, M_SUN_TIME, MPC, STRAIN_CURVE_GIT_SHA, scalar_charge_per_mass


SOURCE_THRESHOLD_HZ = 10.0
MASS_1 = 5.0
MASS_2 = 10.0
REDSHIFT = 0.01


def phase_space(frequency, threshold, multipole):
    """Momentum and outgoing group-velocity factors for harmonic radiation."""
    return np.maximum(1 - (threshold / frequency)**2, 0)**(multipole + 0.5)


def contrast():
    frequencies = np.array([5.0, 8.0, 20.0])
    fixed = 1 + phase_space(frequencies, SOURCE_THRESHOLD_HZ, 1)

    def pair_error(threshold):
        shape = phase_space(frequencies, threshold, 1)
        if shape[0] == 0:
            return 1.0
        # For a common positive amplitude, each bin defines an allowed interval.
        # The worst incompatible interval pair sets the minimax residual.
        pair_numerator = np.abs(fixed[:, None] * shape - fixed * shape[:, None])
        return float(np.max(pair_numerator / (shape[:, None] + shape)))

    # The optimum lies where the (5, 8) and (8, 20) interval gaps meet.
    # Their opposite monotonicities certify the global minimum.
    def gap_crossing(threshold):
        shape = phase_space(frequencies, threshold, 1)
        gap_58 = (shape[1] - shape[0]) / (shape[0] + shape[1])
        gap_820 = (fixed[2] * shape[1] - shape[2]) / (shape[1] + shape[2])
        return gap_58 - gap_820

    threshold = brentq(gap_crossing, 0.0, 5.0)
    shape = phase_space(frequencies, threshold, 1)
    error = pair_error(threshold)
    scale = np.max((fixed - error) / shape)
    assert abs(float(np.max(np.abs(scale * shape - fixed))) - error) < 1e-12
    assert abs(error - (shape[1] - shape[0]) / (shape[1] + shape[0])) < 1e-12
    return {
        "frequencies_source_hz": frequencies.tolist(),
        "two_field_normalized_dipole_strengths": fixed.tolist(),
        "best_single_field_threshold_hz": threshold,
        "best_single_field_shared_amplitude": float(scale),
        "best_single_field_normalized_strengths": (scale * shape).tolist(),
        "single_field_minimax_error_in_low_frequency_signal_units": error,
    }


def matching_radius_bound(mass):
    wavelength_m = C / (pi * SOURCE_THRESHOLD_HZ)
    horizon_m = 2 * mass * M_SUN_LENGTH
    ratio = horizon_m / wavelength_m
    window = (18 / (11 * ratio**2))**0.2
    truncation = window**-3 + 11 / 12 * (ratio * window)**2
    return {
        "mass_solar": mass,
        "horizon_to_reduced_wavelength": ratio,
        "buffer_radius_in_horizon_units": window,
        "relative_current_matching_remainder_bound": truncation,
    }


def strain_screen(samples, spectrum):
    frequency = np.geomspace(5.0, 80.0, samples)
    threshold = SOURCE_THRESHOLD_HZ / (1 + REDSHIFT)
    # Include the in-band threshold exactly for the quadrature comparison.
    frequency = np.sort(np.append(frequency, threshold))
    eta = MASS_1 * MASS_2 / (MASS_1 + MASS_2)**2
    total = (MASS_1 + MASS_2) * (1 + REDSHIFT) * M_SUN_TIME
    chirp = eta**0.6 * total
    v = (pi * total * frequency)**(1 / 3)
    gr_chirp = (96 / 5) * pi**(8 / 3) * chirp**(5 / 3) * frequency**(11 / 3)
    charge_1, charge_2 = map(scalar_charge_per_mass, (MASS_1, MASS_2))
    d = charge_1 - charge_2
    q_bar = (MASS_2 * charge_1 + MASS_1 * charge_2) / (MASS_1 + MASS_2)
    yukawa_radius = threshold / frequency * v
    force = (2 / 3) * charge_1 * charge_2 * (
        1 + yukawa_radius + 2 * yukawa_radius**2
    ) * np.exp(-yukawa_radius)
    dipole = (5 / 96) * d**2 / v**2 * phase_space(frequency, threshold, 1)
    quadrupole = q_bar**2 / 6 * phase_space(frequency, threshold / 2, 2)

    def phase(frac):
        slope = cumulative_trapezoid(-2 * pi * frac / gr_chirp, frequency, initial=0)
        return cumulative_trapezoid(slope, frequency, initial=0)

    target = phase(force + dipole + quadrupole)
    anchored_dipole_phase = phase(dipole)
    assert np.all(anchored_dipole_phase[frequency <= threshold] == 0)
    bin_width = np.empty_like(frequency)
    bin_width[1:-1] = (frequency[2:] - frequency[:-2]) / 2
    bin_width[0] = (frequency[1] - frequency[0]) / 2
    bin_width[-1] = (frequency[-1] - frequency[-2]) / 2
    noise = np.exp(np.interp(np.log(frequency), np.log(spectrum[:, 0]), np.log(spectrum[:, 1])))
    amplitude = sqrt(5 / 24) * pi**(-2 / 3) * chirp**(5 / 6)
    amplitude *= frequency**(-7 / 6) / (50 * MPC / C)
    weights = 2 * amplitude * np.sqrt(bin_width) / noise
    x = frequency / threshold

    def norm_after_fit(shapes, cutoff=1e-12):
        basis = np.column_stack(shapes) * weights[:, None]
        basis /= np.linalg.norm(basis, axis=0)
        vectors, singular, _ = np.linalg.svd(basis, full_matrices=False)
        vectors = vectors[:, singular >= cutoff * singular[0]]
        target_w = target * weights
        projection = vectors @ (vectors.T @ target_w)
        return float(np.linalg.norm(target_w - projection))

    match = [np.ones_like(x), x]
    match_massless = [*match, x**(-7 / 3), x**(-5 / 3)]
    powers = (-1, -2/3, -1/3, 1/3, 2/3, 5/3, 7/3, -34/9, -13/3)
    enlarged = [*match_massless, *(x**power for power in powers), np.log(x), x**(1/3) * np.log(x)]
    intrinsic_threshold_chirp = float(np.interp(threshold, frequency, gr_chirp))
    return {
        "tensor_snr_ce40": float(np.linalg.norm(weights)),
        "massive_effect_norm_ce40_after_time_and_phase_only": norm_after_fit(match),
        "massive_effect_norm_ce40_after_free_massless_dipole_and_chirp_mass": norm_after_fit(match_massless),
        "massive_effect_norm_ce40_after_enlarged_conventional_span": norm_after_fit(enlarged),
        "enlarged_fit_norm_with_tighter_svd_cutoff": norm_after_fit(enlarged, 1e-14),
        "massive_dipole_phase_at_source_20_hz_anchored_at_threshold_rad": float(
            np.interp(20 / (1 + REDSHIFT), frequency, anchored_dipole_phase)
        ),
        "detector_dipole_threshold_hz": threshold,
        "detector_threshold_chirp_rate_hz_per_s": intrinsic_threshold_chirp,
        "estimated_adiabatic_edge_width_hz": sqrt(intrinsic_threshold_chirp / (2 * pi)),
    }


def evaluate():
    curve = Path(__file__).resolve().parent / "data" / "CE40_ASD.txt"
    raw = curve.read_bytes()
    blob = sha1(("blob " + str(len(raw)) + "\0").encode() + raw).hexdigest()
    if blob != STRAIN_CURVE_GIT_SHA:
        raise ValueError("Unexpected CE40 amplitude spectrum")
    spectrum = np.loadtxt(curve)
    result = strain_screen(32769, spectrum)
    control = strain_screen(16385, spectrum)
    name = "massive_effect_norm_ce40_after_enlarged_conventional_span"
    assert abs(result[name] - control[name]) < 1e-4 * result[name]
    result["enlarged_fit_norm_resolution_difference"] = abs(result[name] - control[name])
    return {
        "threshold_source_tensor_hz": SOURCE_THRESHOLD_HZ,
        "massive_field_rest_energy_ev": 4.135667696e-15 * SOURCE_THRESHOLD_HZ / 2,
        "matching_current": [matching_radius_bound(mass) for mass in (MASS_1, MASS_2)],
        "dipole_comparison": contrast(),
        "strain_screen_5_to_80_hz_z_0p01_effective_distance_50_mpc": result,
    }


if __name__ == "__main__":
    print(json.dumps(evaluate(), indent=2, sort_keys=True))
