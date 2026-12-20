"""Replay the closed-chain, continuum, and one-pole response comparisons."""

import argparse
import json
from math import atan, exp, expm1, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.optimize import linprog, minimize_scalar
from scipy.special import gammaln


def chain_matrices(sites, spacing, boundary, stiffness, ratio):
    weights = np.full(sites + 1, stiffness * spacing)
    weights[0] = boundary
    spring = stiffness / spacing
    diagonal = np.full(sites + 1, spring * (1 + ratio**2))
    diagonal[0] = spring * ratio**2
    diagonal[-1] = spring
    off_diagonal = np.full(sites, -spring * ratio)
    return weights, diagonal, off_diagonal


def boundary_pole(sites, spacing, boundary, stiffness, ratio):
    norm = boundary + stiffness * spacing * np.sum(
        ratio ** (2 * np.arange(1, sites + 1, dtype=float))
    )
    return 1 / norm


def finite_response(momentum, spacing, length, boundary, stiffness, mass):
    sites = round(length / spacing)
    ratio = exp(-mass * spacing)
    weights, diagonal, off_diagonal = chain_matrices(
        sites, spacing, boundary, stiffness, ratio
    )
    band = np.zeros((3, sites + 1))
    band[0, 1:] = off_diagonal
    band[-1, :-1] = off_diagonal
    source = np.zeros(sites + 1)
    source[0] = 1
    response = []
    for q in momentum:
        band[1] = diagonal + q**2 * weights
        displacement = solve_banded((1, 1), band, source)[0]
        response.append(q**2 * displacement)
    return np.array(response)


def chain_spectrum(sites, spacing, boundary, stiffness, ratio):
    weights, diagonal, off_diagonal = chain_matrices(
        sites, spacing, boundary, stiffness, ratio
    )
    mass_squared, vectors = eigh_tridiagonal(
        diagonal / weights, off_diagonal / np.sqrt(weights[:-1] * weights[1:])
    )
    return mass_squared, vectors[0] ** 2 / boundary


def continuum_propagator(s, boundary, stiffness, mass):
    root = np.sqrt(s + mass**2)
    # Rationalize the self-energy to retain accuracy near the common pole.
    return 1 / (s * (boundary + stiffness / (root + mass)))


def spectral_density(mass_squared, boundary, stiffness, mass):
    if mass_squared <= mass**2:
        return 0.0
    p = sqrt(mass_squared - mass**2)
    return stiffness * p / (
        pi * ((boundary * mass_squared + stiffness * mass) ** 2 + stiffness**2 * p**2)
    )


def spectral_integral(boundary, stiffness, mass, momentum=None, radius=None):
    # Map the full continuum to a finite interval with p = tan(pi*x/2).
    def integrand(x):
        theta = x * pi / 2
        p = np.tan(theta)
        mass_squared = mass**2 + p**2
        measure = pi * p / np.cos(theta) ** 2
        density = spectral_density(mass_squared, boundary, stiffness, mass)
        if radius is not None:
            return measure * density * exp(-radius * sqrt(mass_squared))
        if momentum is None:
            return measure * density
        return measure * density * momentum**2 / (momentum**2 + mass_squared)

    value, _ = quad(integrand, 0, 1, epsabs=2e-13, epsrel=2e-12)
    return value


def minimum_one_pole_error():
    momentum = np.array([1 / 3, 1.0, 3.0])
    target = momentum / (1 + momentum)
    error = (8 - sqrt(34)) / 40
    inverse = 1 / (target + np.array([-error, error, -error]))
    slope = (inverse[0] - inverse[-1]) / (9 - 1 / 9)
    intercept = inverse[-1] - slope / 9
    amplitude = 1 / intercept
    gap_squared = slope / intercept
    values = amplitude * momentum**2 / (momentum**2 + gap_squared)

    # Independently optimize the amplitude by linear programming for each gap.
    def best_error(gap_squared):
        shape = momentum**2 / (momentum**2 + gap_squared)
        matrix = np.column_stack((np.r_[shape, -shape], -np.ones(6)))
        return linprog([0, 1], A_ub=matrix, b_ub=np.r_[target, -target]).fun

    numerical = minimize_scalar(
        best_error, method="bounded", bounds=(0, 4), options={"xatol": 1e-10}
    )
    return {
        "q_over_gamma": momentum.tolist(),
        "relative_continuum": target.tolist(),
        "calibrated_one_pole": (momentum**2 / (1 + momentum**2)).tolist(),
        "best_one_pole": values.tolist(),
        "best_amplitude_per_relative_uv_amplitude": amplitude,
        "best_gap_over_gamma": sqrt(gap_squared),
        "certified_minimax_error": error,
        "numerical_minimax_error": float(numerical.fun),
    }


def de_sitter_light_variance(efolds, hubble, boundary, stiffness):
    """Light boundary power divided by H**2 / M_P**2."""
    gamma = stiffness / boundary
    light_cutoff = min(gamma, hubble / 10)
    mass_scale = hubble / sqrt(efolds)

    def integrand(x):
        mass = x * mass_scale
        mass_ratio_squared = (mass / hubble) ** 2
        nu = sqrt(9 / 4 - mass_ratio_squared)
        tilt = 2 * mass_ratio_squared / (1.5 + nu)
        window = -expm1(-tilt * efolds) / tilt if tilt else efolds
        amplitude = exp((2 * nu - 3) * log(2) + 2 * (gammaln(nu) - gammaln(1.5)))
        density = 2 * gamma / (pi * boundary * (gamma**2 + mass**2))
        return density * amplitude * window * mass_scale

    light_power, _ = quad(integrand, 0, light_cutoff / mass_scale)
    return light_power / (4 * pi**2)


def replay():
    # These dimensionless inputs illustrate the spectrum. They are not a fit.
    stiffness, common_boundary, relative_boundary, common_mass = 1.0, 1.0, 3.0, 8.0
    gamma = stiffness / relative_boundary
    common_pole = 1 / (common_boundary + stiffness / (2 * common_mass))
    qs = gamma * np.array([1 / 20, 1 / 3, 1.0, 3.0, 4.0])
    common = qs**2 * continuum_propagator(qs**2, common_boundary, stiffness, common_mass)
    relative = qs**2 * continuum_propagator(qs**2, relative_boundary, stiffness, 0)
    diagonal = (common + relative) / 2
    mixed = (common - relative) / 2
    delta_diagonal = float(diagonal[-1] - diagonal[0])
    delta_mixed = float(mixed[-1] - mixed[0])
    relative_only_delta = (relative[-1] - relative[0]) * np.array([[1, -1], [-1, 1]]) / 2

    convergence = []
    for spacing in (0.1, 0.05, 0.025, 0.0125):
        length = 600
        sites = round(length / spacing)
        common_discrete = finite_response(
            qs, spacing, length, common_boundary, stiffness, common_mass
        )
        relative_discrete = finite_response(
            qs, spacing, length, relative_boundary, stiffness, 0
        )
        convergence.append({
            "spacing": spacing,
            "length": length,
            "links": sites,
            "max_common_response_error": float(np.max(np.abs(common_discrete - common))),
            "max_relative_response_error": float(np.max(np.abs(relative_discrete - relative))),
            "common_pole": float(boundary_pole(
                sites, spacing, common_boundary, stiffness, exp(-common_mass * spacing)
            )),
            "relative_pole": float(boundary_pole(
                sites, spacing, relative_boundary, stiffness, 1
            )),
        })

    finite_poles = []
    for length in (6, 60, 600):
        spacing = 0.05
        sites = round(length / spacing)
        finite_poles.append({
            "length": length,
            "common_pole": float(boundary_pole(
                sites, spacing, common_boundary, stiffness, exp(-common_mass * spacing)
            )),
            "relative_pole": float(boundary_pole(
                sites, spacing, relative_boundary, stiffness, 1
            )),
            "both_uniform_relative_to_common_pole": float(boundary_pole(
                sites, spacing, common_boundary, stiffness, 1
            )),
            "relative_pole_with_localization": float(boundary_pole(
                sites, spacing, relative_boundary, stiffness, exp(-common_mass * spacing)
            )),
        })

    spectral_checks = []
    for channel, boundary, mass, pole, values in (
        ("common", common_boundary, common_mass, common_pole, common),
        ("relative", relative_boundary, 0.0, 0.0, relative),
    ):
        integral = spectral_integral(boundary, stiffness, mass)
        reconstruction = [
            pole + spectral_integral(boundary, stiffness, mass, q) for q in qs
        ]
        spectral_checks.append({
            "channel": channel,
            "pole": pole,
            "continuum_weight": integral,
            "spectral_total": integral + pole,
            "expected_total": 1 / boundary,
            "max_response_reconstruction_error": float(np.max(np.abs(values - reconstruction))),
        })

    near_gr_checks = []
    shared_same_sector_residue = common_pole / 2
    for relative_radius in (0.01, 1.0, 10.0, 100.0):
        radius = relative_radius / gamma
        same_sector_continuum = (
            spectral_integral(common_boundary, stiffness, common_mass, radius=radius)
            + spectral_integral(relative_boundary, stiffness, 0, radius=radius)
        ) / 2
        near_gr_checks.append({
            "radius_times_gamma": relative_radius,
            "same_sector_continuum_residue": same_sector_continuum,
            "slow_potential_fractional_change": 4 / 3 * (
                same_sector_continuum / shared_same_sector_residue
            ),
            "light_to_slow_ratio": (shared_same_sector_residue + same_sector_continuum) / (
                shared_same_sector_residue + 4 / 3 * same_sector_continuum
            ),
        })
    short_distance_continuum = (
        1 / common_boundary + 1 / relative_boundary - common_pole
    ) / 2
    short_distance_slip = (
        -2 * short_distance_continuum / (
            3 * shared_same_sector_residue + 4 * short_distance_continuum
        )
    )

    # Closed real-time dynamics of a normalized relative response to a step.
    gamma_time = np.array([0, 0.5, 1, 2, 4, 6])
    expected_step = -np.expm1(-gamma_time)
    step_checks = []
    for spacing in (0.1, 0.05, 0.025):
        length = 24
        mass_squared, residues = chain_spectrum(
            round(length / spacing), spacing, relative_boundary, stiffness, 1
        )
        frequencies = np.sqrt(np.maximum(mass_squared, 0))
        step = relative_boundary * (1 - np.cos(
            np.outer(gamma_time / gamma, frequencies)
        )) @ residues
        step_checks.append({
            "spacing": spacing,
            "max_step_error": float(np.max(np.abs(step - expected_step))),
            "minimum_mass_squared": float(mass_squared[0]),
            "spectral_sum": float(np.sum(residues)),
            "values": step.tolist(),
        })

    # Use fixed timelike invariant frequencies below the common threshold.
    timelike = gamma * np.array([1 / 3, 1.0, 3.0])
    retarded_s = -timelike**2 - 1e-15j
    plus_imaginary = continuum_propagator(
        retarded_s, common_boundary, stiffness, common_mass
    ).imag
    minus_imaginary = continuum_propagator(
        retarded_s, relative_boundary, stiffness, 0
    ).imag
    minus_expected = stiffness / (
        timelike * (relative_boundary**2 * timelike**2 + stiffness**2)
    )
    same_noise = (plus_imaginary + minus_imaginary) / 2
    mixed_noise = (plus_imaginary - minus_imaginary) / 2

    # Two Gaussian source histories related by interchange, in one spatial
    # Fourier mode with |k| = gamma and hbar = 1.
    def gaussian_record_integrand(mass, energy_power):
        energy = sqrt(gamma**2 + mass**2)
        density_per_mass = (2 / (pi * relative_boundary)) * gamma / (gamma**2 + mass**2)
        return density_per_mass * exp(-(energy / gamma) ** 2) * energy**energy_power

    record_exponent = quad(gaussian_record_integrand, 0, np.inf, args=(-1,))[0] / 2
    relative_energy = quad(gaussian_record_integrand, 0, np.inf, args=(0,))[0] / 4
    light_variance_asymptotic = sqrt(6) * gamma / (4 * pi**(5 / 2) * stiffness)

    return {
        "illustrative_inputs": {
            "stiffness": stiffness,
            "common_boundary": common_boundary,
            "relative_boundary": relative_boundary,
            "common_continuum_gap": common_mass,
            "gamma": gamma,
        },
        "spacelike_probes": [{
            "q_over_gamma": float(q / gamma),
            "common": float(c),
            "relative": float(r),
            "same_sector": float(a),
            "mixed_sector": float(b),
            "same_sector_slow_force": float(common_pole / 2 + 4 / 3 * (a - common_pole / 2)),
            "same_sector_light_response": float(a),
            "scalar_relative_completion_same_sector_slow_per_gr": float(1 + 2 * r),
            "scalar_relative_completion_mixed_sector_slow_per_gr": float(1 - 2 * r),
            "scalar_relative_completion_light_per_gr": 1.0,
        } for q, c, r, a, b in zip(qs, common, relative, diagonal, mixed, strict=True)],
        "matched_band_delta": {
            "same_sector": delta_diagonal,
            "mixed_sector": delta_mixed,
            "cauchy_schwarz_slack": delta_diagonal**2 - delta_mixed**2,
            "rank_one_relative_control_slack": float(np.linalg.det(relative_only_delta)),
            "same_sector_slow_force": 4 / 3 * delta_diagonal,
            "same_sector_light_response": delta_diagonal,
        },
        "common_pole": common_pole,
        "common_relative_matching": {
            "from_common": 2 * common_mass * (1 / common_pole - common_boundary),
            "from_relative": gamma * relative_boundary,
        },
        "finite_pole_checks": finite_poles,
        "continuum_convergence": convergence,
        "spectral_checks": spectral_checks,
        "one_pole_comparison": minimum_one_pole_error(),
        "closed_relative_step": {
            "gamma_time": gamma_time.tolist(),
            "continuum": expected_step.tolist(),
            "finite_chains_length_24": step_checks,
        },
        "subgap_vacuum_noise_over_hbar": {
            "p_over_gamma": (timelike / gamma).tolist(),
            "same_sector": same_noise.tolist(),
            "mixed_sector": mixed_noise.tolist(),
            "max_relative_imaginary_response_error": float(np.max(
                np.abs(minus_imaginary - minus_expected)
            )),
        },
        "point_source_potential": {
            "short_distance_constant_ppn_gamma_minus_one": short_distance_slip,
            "distance_dependent": near_gr_checks,
        },
        "scalar_relative_short_distance_ppn_gamma_minus_one": (
            -4 / relative_boundary / (1 + 2 / relative_boundary)
        ),
        "coherent_history_record": {
            "overlap_exponent": record_exponent,
            "trace_distance_with_complete_mode_access": sqrt(-np.expm1(-2 * record_exponent)),
            "relative_energy_per_history": relative_energy,
        },
        "direct_de_sitter_lift": [{
            "hubble_over_gamma": ratio,
            "relative_weight_below_higuchi_bound": 2 / pi * atan(sqrt(2) * ratio),
        } for ratio in (0.0, 0.01, 0.1, 1.0)],
        "scalar_de_sitter_superhorizon_variance": {
            "hubble_over_gamma": 1.0,
            "light_mass_cutoff_over_hubble": 0.1,
            "normalization": "M_P**2 / H**2 times the dimensionless boundary variance",
            "asymptotic_variance_per_sqrt_efolds": light_variance_asymptotic,
            "finite_duration": [{
                "efolds": efolds,
                "light_sector_variance": de_sitter_light_variance(
                    efolds, gamma, relative_boundary, stiffness
                ),
                "leading_variance": light_variance_asymptotic * sqrt(efolds),
            } for efolds in (100, 10_000, 1_000_000)],
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write JSON to this path.")
    args = parser.parse_args()
    report = json.dumps(replay(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(report, encoding="utf-8")
    else:
        print(report, end="")
