"""Replay the spherical charge matching and the timing error account."""

import json
from math import pi, sqrt

import sympy as sp

from replay import ACTION_LENGTH_KM, C, M_SUN_LENGTH, M_SUN_TIME, timing


def curvature_matching():
    r, m = sp.symbols("r m", positive=True)
    f = 1 - 2 * m / r
    # Strip the factor lambda^2 from the regular scalar gradient.
    p = -(1 + 2 * m / r + 4 * m**2 / r**2) / (2 * m * r**2)
    horizon = 2 * m
    assert sp.simplify(sp.diff(r**2 * f * p, r) + 12 * m**2 / r**4) == 0
    assert (r**2 * f * p).subs(r, horizon) == 0
    assert sp.limit(r**2 * p, r, sp.oo) == -1 / (2 * m)

    # Strip lambda^4 from the static metric corrections. N is the lapse
    # and mu is the mass function, with fixed normalization at infinity.
    mu_prime = r**2 * f * p**2 / 2 + p * (f - 1) * sp.diff(f, r)
    mu_prime -= 2 * sp.diff(p * (f - 1) * f, r)
    lapse_prime = r * p**2 - 2 * (f - 1) * sp.diff(p, r) / r
    delta_mu = -sp.integrate(sp.expand(mu_prime), (r, horizon, sp.oo))
    delta_lapse = -sp.integrate(sp.expand(lapse_prime), (r, horizon, sp.oo))
    from_metric = sp.simplify(m**4 * (
        delta_lapse - 2 * mu_prime.subs(r, horizon) - delta_mu / m
    ))

    # Independent free-energy check. Per common coupling, each term is
    # -A/m^3. Differentiating beta*F and holding ADM mass fixed gives 2A.
    sgb_free_energy = -sp.integrate(sp.expand(r**2 * f * p**2 / 2), (r, horizon, sp.oo))
    cubic_free_energy = -sp.integrate(96 * m**3 / (4 * r**7), (r, horizon, sp.oo))
    sgb_coefficient = -2 * m**3 * sgb_free_energy
    cubic_coefficient = -2 * m**3 * cubic_free_energy
    assert from_metric == sgb_coefficient == sp.Rational(73, 480)
    assert cubic_coefficient == sp.Rational(1, 8)
    return sgb_coefficient, cubic_coefficient


def cross_channel_check(reference, cubic_kappa_shift):
    # Infer the squared charge contrast directly from the timed eccentric orbit.
    timed_bh = reference["black_hole_mass_solar"]
    pulsar = reference["pulsar_mass_solar"]
    period = reference["orbital_period_s"]
    excess = abs(reference["scalar_excess_pdot_s_per_s"])
    eccentricity = reference["eccentricity"]
    enhancement = (1 + eccentricity**2 / 2) / (1 - eccentricity**2)**2.5
    timed_eta = timed_bh * pulsar / (timed_bh + pulsar)**2
    timed_v = reference["orbital_v_over_c"]
    timed_charge_squared = excess / (2 * pi * timed_eta * timed_v**3 * enhancement)
    assert abs(timed_charge_squared / reference["scalar_charge_over_black_hole_mass"]**2 - 1) < 1e-14

    # A separately observed nonspinning binary has holes of 5 and 10 solar masses.
    heavy_bh = 2 * timed_bh
    gw_mass = timed_bh + heavy_bh
    gw_eta = timed_bh * heavy_bh / gw_mass**2
    single_charge_ratio = (timed_bh / heavy_bh)**2
    dipole_strength_ratio = (1 - single_charge_ratio)**2
    phase_coefficient = -5 * timed_charge_squared * dipole_strength_ratio / (7168 * gw_eta)
    ten_hertz_v = (pi * gw_mass * M_SUN_TIME * 10)**(1 / 3)

    # Calibrate out the light-hole charge. Only the mass dependence of the
    # cubic curvature correction survives in ratios of dipole strengths.
    heavier_relative_change = (timed_bh / heavy_bh)**4 - 1
    timing_ratio_change = 2 * cubic_kappa_shift * heavier_relative_change
    gw_ratio_change = -single_charge_ratio / (1 - single_charge_ratio) * timing_ratio_change
    reduced_mass_ratio = (heavy_bh / (heavy_bh + pulsar)) / (timed_bh / (timed_bh + pulsar))
    heavy_timing_excess = -excess * reduced_mass_ratio * single_charge_ratio**2
    return {
        "bh_bh_reduced_squared_charge_contrast_over_bh_ns": dipole_strength_ratio,
        "bh_bh_fourier_phase_v_to_minus7_coefficient": phase_coefficient,
        "bh_bh_raw_fourier_phase_at_10_hz_radians_zero_redshift": phase_coefficient * ten_hertz_v**-7,
        "bh_bh_fractional_dipole_strength_change_per_unit_b3_after_timing_calibration": gw_ratio_change,
        "10_solar_mass_bh_timing_excess_same_orbit_s_per_s": heavy_timing_excess,
        "10_solar_mass_bh_timing_ratio_fractional_change_per_unit_b3": timing_ratio_change,
        "10_solar_mass_bh_timing_change_per_unit_b3_after_5_solar_mass_calibration_s_per_s": (
            heavy_timing_excess * timing_ratio_change
        ),
    }


def evaluate():
    sgb_coefficient, cubic_coefficient = curvature_matching()
    reference = timing()
    length_km = ACTION_LENGTH_KM
    mass_km = reference["black_hole_mass_solar"] * M_SUN_LENGTH / 1000
    epsilon = (length_km / mass_km)**2
    sgb_kappa_shift = float(sgb_coefficient) * epsilon**2
    cubic_kappa_shift = float(cubic_coefficient) * epsilon**2
    excess = abs(reference["scalar_excess_pdot_s_per_s"])
    spin_min = reference["lowest_dipole_fraction_for_abs_spin_up_to_point_two"]
    orbital_radius = reference["orbital_radius_m"]
    velocity = reference["orbital_v_over_c"]
    hbar_c_ev_m = 1.973269804e-7
    cutoff_reference = hbar_c_ev_m / (1000 * length_km)
    reduced_planck_mass_ev = 2.435e27
    null_margin = abs(reference["gr_rejection_boundary_s_per_s_at_5sigma"])
    return {
        "convention": "Cubic term b3*l^4*C3 in the Einstein normalization, l=lambda for this table",
        "scales": {
            "mass_length_km": mass_km,
            "schwarzschild_radius_km": 2 * mass_km,
            "semimajor_axis_km": orbital_radius / 1000,
            "reduced_dipole_wavelength_km": C * reference["orbital_period_s"] / (2000 * pi),
            "formal_flat_space_strong_coupling_ev": (reduced_planck_mass_ev * cutoff_reference**2)**(1 / 3),
            "inverse_action_length_ev": cutoff_reference,
            "inverse_schwarzschild_radius_ev": hbar_c_ev_m / (2000 * mass_km),
            "horizon_to_semimajor_axis_ratio": 2000 * mass_km / orbital_radius,
            "lambda_over_mass_squared": epsilon,
            "pn_x": velocity**2,
            "tail_counting_parameter": velocity**3,
        },
        "nonspinning_static_matching": {
            "sgb_relative_kappa_shift_coefficient": str(sgb_coefficient),
            "cubic_relative_kappa_shift_coefficient": str(cubic_coefficient),
            "sgb_relative_kappa_shift": sgb_kappa_shift,
            "cubic_relative_kappa_shift_per_unit_b3": cubic_kappa_shift,
            "sgb_dipole_pdot_shift_s_per_s": -2 * excess * sgb_kappa_shift,
            "cubic_dipole_pdot_shift_per_unit_b3_s_per_s": -2 * excess * cubic_kappa_shift,
            "max_abs_pdot_shift_from_two_computed_terms_for_abs_b3_le_1_s_per_s": (
                2 * excess * (sgb_kappa_shift + cubic_kappa_shift)
            ),
        },
        "timing_allowances": {
            "scalar_excess_reference_s_per_s": reference["scalar_excess_pdot_s_per_s"],
            "pn_x_times_excess_s_per_s": velocity**2 * excess,
            "pn_x_times_gr_s_per_s": velocity**2 * abs(reference["gr_pdot_s_per_s"]),
            "tail_parameter_times_excess_s_per_s": velocity**3 * excess,
            "frozen_candidate_allowance_s_per_s": 0.05 * excess,
            "remaining_allowance_after_max_spin_suppression_s_per_s": excess * (spin_min - 0.95),
            "remaining_fraction_of_slow_spin_excess_for_net_negative_flux_change": 1 - 0.95 / spin_min,
            "zero_residual_exclusion_requires_signal_fraction_above": null_margin / excess,
            "zero_residual_exclusion_charge_ratio_if_only_charge_varies": sqrt(null_margin / excess),
        },
        "cross_channel_check": cross_channel_check(reference, cubic_kappa_shift),
    }


if __name__ == "__main__":
    print(json.dumps(evaluate(), indent=2, sort_keys=True))
