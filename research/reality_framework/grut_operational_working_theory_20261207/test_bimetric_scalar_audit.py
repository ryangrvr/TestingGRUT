"""Check the fixed scalar stability comparisons and the operational null."""

from fractions import Fraction
import json
from pathlib import Path

import pytest
import sympy as sp

from bimetric_scalar_audit import (
    MODELS, Y, consistent_thermal_lapse_check, one_matter_background, run, vacuum_scalar_response,
)


HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="module")
def replay():
    return run()


def test_both_matched_q2_vacua_have_a_positive_scalar_kinetic_term(replay):
    ref = replay["models"]["reference"]["vacuum_scalar"]
    control = replay["models"]["matched_curvature_control"]["vacuum_scalar"]
    for branches, margins in (
        (ref, [Fraction(3, 8), Fraction(-1, 3), Fraction(3, 2)]),
        (control, [Fraction(3, 16), Fraction(-1, 6), Fraction(3, 4)]),
    ):
        assert [p["higuchi_margin_over_m_squared"] for p in branches] == margins
        assert [p["linear_scalar_vacuum_pass"] for p in branches] == [True, False, True]
        for p in branches:
            mass, hubble = p["mass_squared_over_m_squared"], p["hubble_squared_over_m_squared"]
            # Separate contributions from the Einstein conformal shift,
            # covariant second derivatives and the FP cross term.
            gradient = 3 * mass**2 / 4 + 3 * mass * hubble / 2 - 3 * mass**2 / 2
            assert -gradient == p["scalar_kinetic_coefficient_over_M_minus_squared_m_fourth"]
    assert ref[2]["mass_squared_over_m_squared"] == control[2]["mass_squared_over_m_squared"]


@pytest.mark.parametrize("model,critical,max_density", [
    ("reference", 2.061190096127696, 0.42961252583153076),
    ("matched_curvature_control", 1.562511913334452, 0.21480626291576538),
])
def test_dust_branch_restrictions(replay, model, critical, max_density):
    values = replay["models"][model]["g_only_dust"]
    assert values["gradient_zero_small_y_density_over_m_squared_M_squared"] == pytest.approx(critical)
    assert values["large_y_maximum_density_over_m_squared_M_squared"] == pytest.approx(max_density)
    assert values["large_y_maximum_density_y"] == pytest.approx(1.582567425187283)
    assert values["large_y_fold_hubble_squared_slope_in_y"] > 0
    assert values["early_dust_speed_squared_limit"] == "-1"
    assert values["scalar_speed_at_each_positive_margin_vacuum"] == ["1", "1"]
    exact = one_matter_background(MODELS[model])
    assert exact["kinetic"].subs(Y, sp.Rational(1, 10)) > 0
    assert exact["scalar_speed"].subs(Y, sp.Rational(1, 10)) < 0
    assert exact["scalar_speed"].subs(Y, sp.Rational(1, 4)) > 0
    assert exact["kinetic"].subs(Y, sp.Rational(5, 4)) < 0


def test_matched_two_sector_matter_has_regular_kinetic_but_negative_gradient(replay):
    for model in replay["models"].values():
        for check in model["matched_two_sector_fluids"]:
            assert Fraction(check["witness_kinetic_over_m_squared"]) > 0
            assert Fraction(check["limiting_scalar_speed_squared"]) < 0
            assert check["witness_density_over_m_squared_M_squared"] > check["critical_density_over_m_squared_M_squared"]
            assert check["witness_scalar_speed_squared"] == ("-1/2" if check["w"] == 0 else "-1/7")


def test_curvature_response_solves_the_two_sourced_metric_traces():
    for name, ratio in (("reference", Fraction(-85, 3)), ("matched_curvature_control", Fraction(-185, 3))):
        q = Fraction(2)
        v = vacuum_scalar_response(q, MODELS[name])
        h, m = v["hubble_squared_over_m_squared"], v["mass_squared_over_m_squared"]
        h_trace = v["relative_metric_trace_per_source_trace_over_M_squared_m_squared"]
        ricci_g = v["g_curvature_per_source_trace_over_M_squared"]
        ricci_f = ricci_g + 3 * h * h_trace
        mixing = m * q**2 / (1 + q**2)
        assert -ricci_g - Fraction(3, 2) * mixing * h_trace == 1
        assert -ricci_f + Fraction(3, 2) * mixing * h_trace / q**2 == 0
        assert v["g_to_gr_curvature_response_ratio"] == ratio


def test_proper_thermal_calibration_does_not_split_the_cost():
    data = consistent_thermal_lapse_check()
    assert data["g_normalized_costs"] == data["f_normalized_costs"] == (Fraction(3, 4),) * 2
    assert data["mixed_clock_and_heat_normalized_costs"] == (Fraction(3, 8),) * 2
    assert data["clock_double_ratio_outer_over_inner"] == 1


def test_replay_matches_archive(replay):
    path = HERE / "bimetric_scalar_audit.json"
    assert json.loads(path.read_text()) == json.loads(json.dumps(replay, default=str))
