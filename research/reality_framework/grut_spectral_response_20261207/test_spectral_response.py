from math import erfc, exp, pi, sqrt

import numpy as np
import pytest
from scipy.special import kv

from spectral_response import (
    boundary_pole,
    chain_spectrum,
    continuum_propagator,
    finite_response,
    replay,
)


@pytest.fixture(scope="module")
def report():
    return replay()


@pytest.mark.parametrize("mass", [0, 8])
def test_closed_chain_pole_and_boundary_inversion(mass):
    links, spacing, boundary, stiffness = 64, 0.05, 2.0, 1.0
    ratio = exp(-mass * spacing)
    eigenvalues, residues = chain_spectrum(links, spacing, boundary, stiffness, ratio)
    assert abs(eigenvalues[0]) < 1e-10
    assert eigenvalues[1] > 0
    assert residues[0] == pytest.approx(
        boundary_pole(links, spacing, boundary, stiffness, ratio), rel=1e-10
    )
    assert np.sum(residues) == pytest.approx(1 / boundary, rel=1e-12)
    qs = np.array([0.3, 0.7, 2.0])
    spectral = np.array([np.sum(residues * q**2 / (q**2 + eigenvalues)) for q in qs])
    inverse = finite_response(qs, spacing, links * spacing, boundary, stiffness, mass)
    np.testing.assert_allclose(spectral, inverse, atol=3e-12, rtol=0)


def test_both_convergence_limits_and_controls(report):
    lengths = report["finite_pole_checks"]
    assert lengths[-1]["relative_pole"] < lengths[0]["relative_pole"] / 60
    assert lengths[-1]["both_uniform_relative_to_common_pole"] < 0.002
    assert lengths[-1]["relative_pole_with_localization"] > 0.3
    assert lengths[-1]["common_pole"] > 0.95
    sizes = report["continuum_convergence"]
    common_errors = [row["max_common_response_error"] for row in sizes]
    relative_errors = [row["max_relative_response_error"] for row in sizes]
    assert common_errors == sorted(common_errors, reverse=True)
    assert relative_errors == sorted(relative_errors, reverse=True)
    assert common_errors[-1] < 0.0055
    assert relative_errors[-1] < 0.00045


def test_positive_spectral_reconstruction_and_matrix_bound(report):
    for channel in report["spectral_checks"]:
        assert channel["continuum_weight"] > 0
        assert channel["spectral_total"] == pytest.approx(channel["expected_total"])
        assert channel["max_response_reconstruction_error"] < 2e-12
    delta = report["matched_band_delta"]
    assert delta["same_sector"] > -delta["mixed_sector"] > 0
    assert delta["cauchy_schwarz_slack"] > 0
    assert delta["rank_one_relative_control_slack"] == pytest.approx(0, abs=1e-17)
    assert delta["same_sector_slow_force"] / delta["same_sector_light_response"] == pytest.approx(4 / 3)
    matching = report["common_relative_matching"]
    assert matching["from_common"] == pytest.approx(matching["from_relative"], abs=1e-14)
    # The original rational enhancement decomposes into positive massless
    # and negative massive residues for all spacelike momenta.
    s_values, alpha, tau = np.array([0.01, 0.1, 1, 10]), 0.3, 2.0
    dressed = 1 + alpha / (1 + tau**2 * s_values)
    exchange = (1 + alpha) / s_values - alpha / (s_values + tau**-2)
    np.testing.assert_allclose(dressed, s_values * exchange)
    assert np.all(np.diff(dressed) < 0)


def test_exact_one_pole_minimax_and_free_fit(report):
    comparison = report["one_pole_comparison"]
    target = np.array(comparison["relative_continuum"])
    fitted = np.array(comparison["best_one_pole"])
    error = (8 - sqrt(34)) / 40
    np.testing.assert_allclose(fitted - target, [-error, error, -error], atol=2e-15)
    assert comparison["numerical_minimax_error"] == pytest.approx(error, abs=1e-7)
    inverse = 1 / fitted
    assert inverse[1] == pytest.approx((inverse[0] + 9 * inverse[2]) / 10)


def test_closed_step_and_quantum_noise_match_response(report):
    step = report["closed_relative_step"]
    assert step["finite_chains_length_24"][-1]["max_step_error"] < 0.0013
    assert len(step["continuum"]) == len(step["gamma_time"])
    noise = report["subgap_vacuum_noise_over_hbar"]
    np.testing.assert_allclose(noise["same_sector"], -np.array(noise["mixed_sector"]), atol=7e-12, rtol=0)
    assert noise["max_relative_imaginary_response_error"] < 5e-13
    # The retarded branch is dissipative at positive frequency.
    q = np.array([0.1, 1.0, 8.0])
    retarded = continuum_propagator(-q**2 - 1e-12j, 3.0, 1.0, 0)
    assert np.all(retarded.imag > 0)


def test_point_source_gr_limit_and_adverse_short_distance_slip(report):
    potential = report["point_source_potential"]
    assert potential["short_distance_constant_ppn_gamma_minus_one"] == pytest.approx(-5 / 28)
    farthest = potential["distance_dependent"][-1]
    # The continuum residue on one diagonal tends to 1/(pi*r*stiffness).
    expected = 1 / (pi * 300)
    assert farthest["same_sector_continuum_residue"] == pytest.approx(expected, rel=0.001)
    assert farthest["light_to_slow_ratio"] > 0.999


def test_swapped_histories_leave_physical_relative_records(report):
    record = report["coherent_history_record"]
    expected = exp(-0.5) * (kv(1, 0.5) - kv(0, 0.5)) / (2 * pi)
    assert record["overlap_exponent"] == pytest.approx(expected, rel=1e-10)
    assert record["trace_distance_with_complete_mode_access"] == pytest.approx(
        sqrt(-np.expm1(-2 * expected))
    )
    assert record["relative_energy_per_history"] == pytest.approx(erfc(1) / 12)


def test_unmodified_de_sitter_lift_fails_higuchi_for_all_sampled_positive_h(report):
    lifted = report["direct_de_sitter_lift"]
    assert lifted[0]["relative_weight_below_higuchi_bound"] == 0
    assert all(row["relative_weight_below_higuchi_bound"] > 0 for row in lifted[1:])
    assert lifted[2]["relative_weight_below_higuchi_bound"] == pytest.approx(0.089438521950315)


def test_scalar_relative_variant_predicts_opposite_slow_force_and_gr_light(report):
    for probe in report["spacelike_probes"]:
        same = probe["scalar_relative_completion_same_sector_slow_per_gr"]
        mixed = probe["scalar_relative_completion_mixed_sector_slow_per_gr"]
        light = probe["scalar_relative_completion_light_per_gr"]
        assert same - light == pytest.approx(light - mixed)
        assert same - light == pytest.approx(2 * probe["relative"])
        assert mixed > 0
    assert report["scalar_relative_short_distance_ppn_gamma_minus_one"] == pytest.approx(-0.8)


def test_scalar_horizon_power_approaches_sqrt_efolds_law(report):
    rows = report["scalar_de_sitter_superhorizon_variance"]["finite_duration"]
    ratios = [row["light_sector_variance"] / row["leading_variance"] for row in rows]
    assert 0 < ratios[0] < ratios[1] < ratios[2] < 1
    assert ratios[-1] == pytest.approx(1, rel=0.01)
    assert rows[-1]["light_sector_variance"] / rows[-2]["light_sector_variance"] == pytest.approx(
        10, rel=0.08
    )
