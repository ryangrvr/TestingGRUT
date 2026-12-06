"""Evaluate the fixed scalar–Gauss–Bonnet timing prediction and strain screen."""

import argparse
from hashlib import sha1, sha256
import json
from math import cos, hypot, pi, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
C = 299792458.0
G = 6.67430e-11
M_SUN_TIME = 4.92549094764e-6
M_SUN_LENGTH = M_SUN_TIME * C
MPC = 3.08567758149e22
EPSILON_0 = 8.8541878128e-12
E_SCHWINGER = 1.3233e18
ACTION_LENGTH_KM = 0.50
STRAIN_CURVE_GIT_SHA = "b1c2617bc61cb7e97a3efc967965edfa44a79086"


def scalar_charge_per_mass(mass_solar):
    mass_km = mass_solar * M_SUN_LENGTH / 1000.0
    return ACTION_LENGTH_KM**2 / (2.0 * mass_km**2)


def timing():
    black_hole, pulsar = 5.0, 1.4
    period, eccentricity = 2.45 * 3600.0, 0.088
    total = black_hole + pulsar
    total_seconds = total * M_SUN_TIME
    eta = black_hole * pulsar / total**2
    v = (2.0 * pi * total_seconds / period)**(1.0 / 3.0)
    charge = scalar_charge_per_mass(black_hole)
    dipole_b = 5.0 * charge**2 / 96.0
    lvk_length = ACTION_LENGTH_KM / sqrt(2.0)
    lvk_phase_coeff = -5.0 / 168.0 * (lvk_length / (black_hole * M_SUN_LENGTH / 1000.0))**4
    assert abs(-4.0 * dipole_b / 7.0 - lvk_phase_coeff) < 1.0e-19
    e2 = eccentricity**2
    quadrupole_enhancement = (1.0 + 73.0 * e2 / 24.0 + 37.0 * e2**2 / 96.0) / (1.0 - e2)**3.5
    dipole_enhancement = (1.0 + e2 / 2.0) / (1.0 - e2)**2.5
    quadrupole = -192.0 * pi * eta * v**5 * quadrupole_enhancement / 5.0
    dipole = -192.0 * pi * eta * dipole_b * v**3 * dipole_enhancement / 5.0

    # The anomaly average checks the analytic eccentric scalar luminosity.
    nodes = 65536
    numeric_enhancement = sum(
        (1.0 - eccentricity * cos(2.0 * pi * i / nodes))**-3 for i in range(nodes)
    ) / nodes
    tensor_flux = (32.0 / 5.0) * eta**2 * v**10 * quadrupole_enhancement
    scalar_flux = eta**2 * charge**2 * v**8 * numeric_enhancement / 3.0
    numeric_decay = -3.0 * period * (tensor_flux + scalar_flux) / (eta * total_seconds * v**2)
    assert abs(numeric_enhancement - dipole_enhancement) < 1.0e-12
    assert abs(numeric_decay - quadrupole - dipole) < 1.0e-24

    minimum_spin_factor = (2.0 * sqrt(1.0 - 0.2**2) / (1.0 + sqrt(1.0 - 0.2**2)))**2
    acceleration_mimic = C * dipole / period
    chirp_mass_error_to_mimic = (1.0 + dipole / quadrupole)**0.6 - 1.0
    mass_convert = M_SUN_TIME * C**3 / G
    extremal_charge = sqrt(4.0 * pi * EPSILON_0 * G) * mass_convert
    bh_radius = 2.0 * black_hole * M_SUN_LENGTH
    ns_radius_ceiling = 14000.0
    em_charge_ratio_needed = charge / sqrt(2.0)
    charge_if_all_on_bh = em_charge_ratio_needed * black_hole * extremal_charge
    charge_to_fields = 1.0 / (4.0 * pi * EPSILON_0)
    bh_field_to_schwinger = charge_to_fields * charge_if_all_on_bh / (bh_radius**2 * E_SCHWINGER)
    em_charge_ratio_cap = (
        bh_radius**2 / (black_hole * extremal_charge)
        + ns_radius_ceiling**2 / (pulsar * extremal_charge)
    ) * E_SCHWINGER / charge_to_fields

    # Qualification limits, specified independently of a future measured decay.
    statistical_budget = 1.0e-14
    conventional_systematics = 2.0e-14
    candidate_model_budget = 0.05 * abs(dipole)
    worst_mean_gap = abs(dipole) - 2.0 * conventional_systematics - candidate_model_budget
    chirp_mass_error_example = abs(quadrupole) * (5.0 / 3.0) * 1.0e-3
    eccentricity_slope = (
        (73.0 * eccentricity / 12.0 + 37.0 * eccentricity**3 / 24.0)
        / (1.0 + 73.0 * e2 / 24.0 + 37.0 * e2**2 / 96.0)
        + 7.0 * eccentricity / (1.0 - e2)
    )
    eccentricity_error_example = abs(quadrupole) * eccentricity_slope * 1.0e-4
    example_stat_error = hypot(5.0e-15, chirp_mass_error_example, eccentricity_error_example)
    los_budget_example = period * 3.0e-10 / C
    one_julian_year = 365.25 * 86400.0
    radius = total_seconds * C / v**2
    projected_pulsar_radius_seconds = (black_hole / total) * radius / C
    phase_drift = pi * abs(dipole) * (10.0 * one_julian_year / period)**2

    return {
        "spec_sha256": sha256((HERE / "TIMING_SPEC.md").read_bytes()).hexdigest(),
        "action_coupling_length_km": ACTION_LENGTH_KM,
        "ell_gb_km_in_LVK_convention": lvk_length,
        "sqrt_alpha_gb_km_in_LVK_alternate_convention": lvk_length / (2.0 * pi**0.25),
        "matched_LVK_minus_one_PN_phase_coefficient": lvk_phase_coeff,
        "black_hole_mass_solar": black_hole,
        "pulsar_mass_solar": pulsar,
        "orbital_period_s": period,
        "eccentricity": eccentricity,
        "orbital_v_over_c": v,
        "scalar_charge_over_black_hole_mass": charge,
        "gr_pdot_s_per_s": quadrupole,
        "scalar_excess_pdot_s_per_s": dipole,
        "candidate_pdot_s_per_s": quadrupole + dipole,
        "fractional_excess_decay": dipole / quadrupole,
        "orbital_radius_m": radius,
        "ten_year_edge_on_roemer_shift_scale_s": projected_pulsar_radius_seconds * phase_drift,
        "scalar_extra_power_W": scalar_flux * C**5 / G,
        "formal_quadrature_check_error_s_per_s": abs(numeric_decay - quadrupole - dipole),
        "lowest_dipole_fraction_for_abs_spin_up_to_point_two": minimum_spin_factor,
        "equivalent_unmodeled_line_of_sight_acceleration_m_per_s2": acceleration_mimic,
        "equivalent_fractional_chirp_mass_shift": chirp_mass_error_to_mimic,
        "electric_charge_ratio_difference_needed": em_charge_ratio_needed,
        "electric_charge_C_if_all_on_black_hole": charge_if_all_on_bh,
        "bh_electric_field_over_schwinger_if_all_on_black_hole": bh_field_to_schwinger,
        "minimax_surface_field_over_schwinger_for_both_charged": em_charge_ratio_needed / em_charge_ratio_cap,
        "fraction_of_signal_if_both_surface_fields_at_most_schwinger": (em_charge_ratio_cap / em_charge_ratio_needed)**2,
        "example_statistical_error_s_per_s": example_stat_error,
        "example_los_systematic_s_per_s": los_budget_example,
        "worst_case_mean_difference_s_per_s_with_both_systematic_allowances": worst_mean_gap,
        "worst_case_expected_separation_in_statistical_sigmas": worst_mean_gap / statistical_budget,
        "candidate_rejection_boundary_s_per_s_at_5sigma": dipole + candidate_model_budget + conventional_systematics + 5.0 * statistical_budget,
        "gr_rejection_boundary_s_per_s_at_5sigma": -conventional_systematics - 5.0 * statistical_budget,
    }


def exploratory_strain(curve_file):
    """Phase-only sensitivity screen with an enlarged conventional span."""
    import numpy as np

    curve_bytes = curve_file.read_bytes()
    blob = sha1(("blob " + str(len(curve_bytes)) + "\0").encode() + curve_bytes).hexdigest()
    if blob != STRAIN_CURVE_GIT_SHA:
        raise ValueError("Unexpected Cosmic Explorer curve bytes")
    spectrum = np.loadtxt(curve_file)
    black_hole, neutron_star, redshift, effective_distance = 3.6, 1.4, 0.01, 50.0
    total = (black_hole + neutron_star) * (1.0 + redshift) * M_SUN_TIME
    eta = black_hole * neutron_star / (black_hole + neutron_star)**2
    chirp_mass = eta**0.6 * total
    dipole = 5.0 * scalar_charge_per_mass(black_hole)**2 / 96.0
    frequency = np.geomspace(5.0, 150.0, 16385)
    v = (np.pi * total * frequency)**(1.0 / 3.0)
    target = -3.0 * dipole / (224.0 * eta) * v**-7
    amplitude = sqrt(5.0 / 24.0) * pi**(-2.0 / 3.0) * chirp_mass**(5.0 / 6.0)
    amplitude *= frequency**(-7.0 / 6.0) / (effective_distance * MPC / C)
    noise = np.exp(np.interp(np.log(frequency), np.log(spectrum[:, 0]), np.log(spectrum[:, 1])))
    # Trapezoid weights approximate the continuous detector inner product.
    width = np.gradient(frequency)
    width[[0, -1]] *= 0.5
    weights = 2.0 * amplitude / noise * np.sqrt(width)
    x = frequency / 30.0
    nuisance = [np.ones_like(x), x]
    extrapolated = nuisance + [x**k for k in (-5/3, -1, -2/3, -1/3, 1/3, 2/3, 5/3, 7/3)]
    extrapolated += [np.log(x), x**(1/3) * np.log(x), x**(-34/9), x**(-13/3)]

    def remaining_norm(functions):
        basis = np.column_stack(functions) * weights[:, None]
        basis /= np.linalg.norm(basis, axis=0)
        u, values, _ = np.linalg.svd(basis, full_matrices=False)
        if values[-1] < 1.0e-13:
            raise ArithmeticError("The frequency basis lost numerical rank")
        projection = u @ (u.T @ (weights * target))
        return float(np.linalg.norm(weights * target - projection))

    return {
        "ce40_curve_git_blob": blob,
        "leading_signal_snr": float(np.linalg.norm(weights)),
        "phase_signal_norm_after_time_and_phase": remaining_norm(nuisance),
        "phase_signal_norm_after_enlarged_span": remaining_norm(extrapolated),
        "phase_difference_radians_at_5_10_20_hz": [
            -3.0 * dipole / (224.0 * eta) * (pi * total * hertz)**(-7/3)
            for hertz in (5.0, 10.0, 20.0)
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--curve", type=Path, help="Run the optional strain screen with the pinned CE40 amplitude spectrum")
    args = parser.parse_args()
    values = {"timing": timing()}
    if args.curve is not None:
        values["exploratory_strain"] = exploratory_strain(args.curve)
    print(json.dumps(values, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
