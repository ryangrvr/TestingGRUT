"""Reproduce the common record ledger and the separate vacuum comparison."""

from fractions import Fraction
import json
from math import log, pi, sin, sqrt
from pathlib import Path

import pytest

from closed_record_replay import readout, replay as replay_records
from two_metric_replay import (
    CURVATURE_CONTROL_BETA, REFERENCE_BETA, cosmological_terms, proportional_branch, replay as replay_metrics,
)


HERE = Path(__file__).resolve().parent


@pytest.mark.parametrize("lapse", [sqrt(0.5), sqrt(0.875)])
def test_closed_history_relocates_the_record_at_fixed_cost(lapse):
    for time in (0.0, 0.17, pi / 4, pi / 2, pi):
        data = readout(lapse, time=time)
        transfer = sin(time)**2
        assert data["memory_and_bath_record_distances"] == pytest.approx([1 - transfer, transfer], abs=2e-14)
        assert data["global_record_distance"] == pytest.approx(1)
        assert data["normalized_heat"] == pytest.approx(log(3) * transfer / 4, abs=2e-14)
        assert data["normalized_local_heat"] == pytest.approx(data["normalized_heat"], abs=2e-14)
        assert data["full_entropy_ledger"] == pytest.approx(data["normalized_heat"], abs=2e-14)
        assert data["heat_killing"] == pytest.approx(data["battery_killing_energy_lost"], abs=2e-14)
        assert data["global_entropy_change"] == pytest.approx(0, abs=2e-14)
        assert data["energy_commutator_norm"] == 0


def test_calibration_and_cut_controls():
    data = replay_records()
    cut = data["interaction_cut_control"]
    assert cut["memory_and_bath_record_distances"] == pytest.approx([1, 0])
    assert cut["heat_killing"] == pytest.approx(0, abs=2e-14)
    inner = data["stationary_matched_gap"]["inner"]["full_transfer"]
    outer = data["stationary_matched_gap"]["outer"]["full_transfer"]
    assert inner["final_memory_excited_probability"] == pytest.approx(1/4)
    assert outer["battery_probabilities"] == pytest.approx([3/8, 1/2, 1/8])
    middle = data["stationary_matched_gap"]["inner"]["half_transfer"]
    assert middle["final_bath_excited_probability"] == pytest.approx(3/8)
    assert middle["probability_history_one_conditioned_on_bath_excitation"] == pytest.approx(5/6)
    assert inner["heat_local"] / outer["heat_local"] == pytest.approx(sqrt(7) / 2)
    assert inner["heat_local"] / inner["local_temperature"] == pytest.approx(log(3) / 4)
    same_proper = data["same_proper_gap_control"]
    assert same_proper["inner"]["final_memory_excited_probability"] == pytest.approx(0.315002158)
    assert same_proper["outer"]["final_memory_excited_probability"] == pytest.approx(0.263538461)


def test_proportional_branches_and_health_filter():
    half, equal, twice = replay_metrics()["proportional_branches"]
    assert [b["metric_ratio_q"] for b in (half, equal, twice)] == [Fraction(1, 2), Fraction(1), Fraction(2)]
    assert [b["higuchi_margin_over_m_squared"] for b in (half, equal, twice)] == [
        Fraction(3, 8), Fraction(-1, 3), Fraction(3, 2)
    ]
    assert half["hubble_g_squared_over_m_squared"] == twice["hubble_f_squared_over_m_squared"]
    assert twice["relative_mode_frequency_squared_over_hubble_squared"] == Fraction(1, 44)
    for q in (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(3), Fraction(9, 7)):
        first, second = cosmological_terms(q, REFERENCE_BETA)
        assert q * (first - q**2 * second) == (q**2 - 1) * (q**2 + 1 - Fraction(5, 2) * q)


def test_two_tensor_source_residues_invert_the_direct_kernel():
    for q in (Fraction(1, 2), Fraction(2)):
        branch = proportional_branch(q)
        common = branch["common_tensor_source_residue"]
        relative = branch["relative_tensor_source_residue"]
        mass = branch["fp_mass_squared_over_m_squared"]
        mixing = mass * q**2 / (1 + q**2)
        s = Fraction(3, 7)
        a, b, d = s + mixing, -mixing, s * q**2 + mixing
        det = a * d - b**2
        direct = ((d / det, -b / det), (-b / det, a / det))
        for i in (0, 1):
            for j in (0, 1):
                assert common[i][j] / s + relative[i][j] / (s + mass) == direct[i][j]
            assert relative[i][0] + relative[i][1] * q**2 == 0
        assert common[0][1] == -relative[0][1]


def test_equal_mass_and_source_mixing_leave_curvature_open():
    baseline = proportional_branch(2)
    matched = proportional_branch(2, CURVATURE_CONTROL_BETA)
    for key in ("fp_mass_squared_over_m_squared", "common_tensor_source_residue", "relative_tensor_source_residue"):
        assert baseline[key] == matched[key]
    assert baseline["hubble_g_squared_over_m_squared"] == Fraction(11, 2)
    assert matched["hubble_g_squared_over_m_squared"] == Fraction(47, 8)
    assert matched["passes_de_sitter_higuchi"]


def test_archived_projection_and_record_values():
    records = json.loads((HERE / "closed_record_replay.json").read_text())
    actual = replay_records()
    for site in ("inner", "outer"):
        for moment in ("initial", "half_transfer", "full_transfer"):
            saved = records["stationary_matched_gap"][site][moment]
            now = actual["stationary_matched_gap"][site][moment]
            assert saved["full_entropy_ledger"] == pytest.approx(now["full_entropy_ledger"], abs=2e-14)
            assert saved["memory_and_bath_record_distances"] == pytest.approx(now["memory_and_bath_record_distances"], abs=2e-14)
    written = json.loads((HERE / "two_metric_replay.json").read_text())
    assert written == json.loads(json.dumps(replay_metrics(), default=str))
