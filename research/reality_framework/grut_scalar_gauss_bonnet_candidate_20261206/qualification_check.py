"""Reproduce the source-qualification calculations for the fixed timing test."""

import json
from math import cos, pi, sqrt
from pathlib import Path

from replay import C, M_SUN_TIME, MPC, timing


HERE = Path(__file__).resolve().parent
AU = 149597870700.0
YEAR = 365.25 * 86400.0
MAS_TO_RAD = pi / (180.0 * 3600.0 * 1000.0)
STATISTICAL_LIMIT = 1.0e-14
SYSTEMATIC_LIMIT = 2.0e-14
MODEL_FRACTION = 0.05


def spin_scale(spin):
    factor = sqrt(1.0 - spin**2)
    return (2.0 * factor / (1.0 + factor))**2


def spin_for_signal_fraction(fraction):
    root = sqrt(fraction)
    return sqrt(1.0 - (root / (2.0 - root))**2)


def wide_tertiary(acceleration):
    # Circle seen edge-on at conjunction, with acceleration toward the observer.
    companion_mass = 1.0
    inner_mass = 6.4
    solar_gm = C**3 * M_SUN_TIME
    radius = sqrt(solar_gm * companion_mass / acceleration)
    omega = sqrt(solar_gm * (inner_mass + companion_mass) / radius**3)
    span = 10.0 * YEAR
    distance = MPC / 1000.0
    # First residual Legendre terms after fitting degrees 0--2 and 0--1.
    time_edge = acceleration * omega**2 * span**4 / (1680.0 * C)
    angle_edge = acceleration * omega * span**3 / (120.0 * distance)
    return {
        "outer_radius_au": radius / AU,
        "outer_period_years": 2.0 * pi / (omega * YEAR),
        "line_of_sight_jerk_midpoint_m_per_s3": 0.0,
        "line_of_sight_residual_at_span_edge_ns": time_edge * 1.0e9,
        "sky_residual_at_span_edge_microarcsec": angle_edge / MAS_TO_RAD * 1000.0,
    }


def timing_checks(registered):
    period = registered["orbital_period_s"]
    eccentricity = registered["eccentricity"]
    speed = registered["orbital_v_over_c"]
    charge = registered["scalar_charge_over_black_hole_mass"]
    v2 = speed**2
    total_mass = registered["black_hole_mass_solar"] + registered["pulsar_mass_solar"]
    mass_seconds = total_mass * M_SUN_TIME
    eta = registered["black_hole_mass_solar"] * registered["pulsar_mass_solar"] / total_mass**2
    excess = registered["scalar_excess_pdot_s_per_s"]
    slow_fraction = spin_scale(0.2)
    fast_fraction = spin_scale(0.8)
    fast_excess = excess * fast_fraction
    upper_cut = excess + MODEL_FRACTION * abs(excess) + SYSTEMATIC_LIMIT + 5.0 * STATISTICAL_LIMIT
    gr_cut = -SYSTEMATIC_LIMIT - 5.0 * STATISTICAL_LIMIT

    # Evaluate e-dot both directly and via the energy and angular momentum ledger.
    e_dot = -eta * charge**2 * speed**6 * eccentricity / (
        2.0 * mass_seconds * (1.0 - eccentricity**2)**1.5
    )
    da_over_a = (2.0 / 3.0) * excess / period
    nodes = 65536
    average_r_minus3 = sum(
        (1.0 - eccentricity * cos(2.0 * pi * i / nodes))**-2 for i in range(nodes)
    ) / nodes
    dJ_over_J = -eta * charge**2 * speed**6 * average_r_minus3 / (3.0 * mass_seconds)
    via_balance = (1.0 - eccentricity**2) * (0.5 * da_over_a - dJ_over_J) / eccentricity
    assert abs(via_balance / e_dot - 1.0) < 1.0e-11

    x = (registered["black_hole_mass_solar"] / total_mass) * mass_seconds / v2
    eccentric_delay = abs(e_dot) * 10.0 * YEAR * x / 2.0
    galaxy_scale = 2.32e-10
    relative_pm = 10.0 * MAS_TO_RAD / YEAR
    shklovskii = relative_pm**2 * MPC / 1000.0
    gyro_limit = abs(upper_cut) / period
    spin_period = 5.0e-3
    spin_i = 1.0e38
    mass_kg = mass_seconds * C**3 / 6.67430e-11
    spin_loss_factor = 2.0 * spin_i * (2.0 * pi / spin_period)**2 / (mass_kg * C**2)

    assert abs(upper_cut - registered["candidate_rejection_boundary_s_per_s_at_5sigma"]) < 1.0e-27
    assert abs(gr_cut - registered["gr_rejection_boundary_s_per_s_at_5sigma"]) < 1.0e-27
    return {
        "spin_factor_at_0p2": slow_fraction,
        "spin_factor_at_0p8": fast_fraction,
        "fractional_excess_decay_at_0p8": registered["fractional_excess_decay"] * fast_fraction,
        "near_gr_rejection_threshold_if_spin_0p8_and_recentered_s_per_s": (
            fast_excess + MODEL_FRACTION * abs(fast_excess) + SYSTEMATIC_LIMIT + 5.0 * STATISTICAL_LIMIT
        ),
        "maximum_measured_spin_for_zero_residual_5sigma_in_recentered_budget": spin_for_signal_fraction(
            (SYSTEMATIC_LIMIT + 5.0 * STATISTICAL_LIMIT) / ((1.0 - MODEL_FRACTION) * abs(excess))
        ),
        "frozen_gr_rejection_boundary_s_per_s": gr_cut,
        "frozen_candidate_near_gr_rejection_boundary_s_per_s": upper_cut,
        "full_budget_acceleration_uncertainty_m_per_s2": C * SYSTEMATIC_LIMIT / period,
        "scalar_eccentricity_derivative_per_s": e_dot,
        "edge_on_eccentricity_delay_scale_10yr_ns": eccentric_delay * 1.0e9,
        "galactic_reference_acceleration_m_per_s2": galaxy_scale,
        "benchmark_pdot_at_galactic_reference_acceleration_s_per_s": period * galaxy_scale / C,
        "shklovskii_example_10mas_per_year_at_1kpc_m_per_s2": shklovskii,
        "shklovskii_example_pdot_s_per_s": period * shklovskii / C,
        "one_solar_mass_tertiary_with_full_mimic_acceleration": wide_tertiary(C * abs(excess) / period),
        "two_clock_rejection_boundary_s_per_s": upper_cut,
        "two_clock_expected_intrinsic_fractional_spindown_ceiling_per_s_at_gr": gyro_limit,
        "two_clock_expected_intrinsic_spindown_ceiling_for_5ms_s_per_s_at_gr": gyro_limit * spin_period,
        "illustrative_spin_mass_loss_factor": spin_loss_factor,
    }


def main():
    recorded = json.loads((HERE / "data" / "results.json").read_text())["timing"]
    rerun = timing()
    assert recorded == rerun
    result = {
        "pinned_timing_fields_reproduced": len(recorded),
        "candidate_pdot_s_per_s": rerun["candidate_pdot_s_per_s"],
        "gr_pdot_s_per_s": rerun["gr_pdot_s_per_s"],
        **timing_checks(rerun),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
