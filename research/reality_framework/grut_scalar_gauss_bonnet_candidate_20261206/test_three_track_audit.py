"""Recompute the fixed three-track forecast and test its adverse controls."""

import json

import pytest

from three_track_audit import HERE, mismatch_budget, portal_spectrum, run


@pytest.fixture(scope="module")
def replay():
    return run()


def test_original_multiband_and_waveform_budget(replay):
    point = replay["benchmark"]
    assert (point["lambda_km"], point["source_f0_hz"], point["distance_mpc"]) == (0.5, 10.0, 50.0)
    assert point["masses_solar"] == [3.0, 1.4]
    assert point["massive_rest_energy_ev"] == pytest.approx(2.067833848e-14, rel=1e-12, abs=0)
    scores = replay["track1"]["separation_and_mismatch"]
    selected = scores["original_selected_PN"]
    broad = scores["original_broad_ground_PN"]
    assert selected["phase_separation"] == pytest.approx(11.2312840, abs=1e-5)
    assert broad["phase_separation"] == pytest.approx(1.7339604, abs=1e-4)
    assert selected["max_mismatch_retaining_norm_5"] == pytest.approx(1.981668e-6)
    assert broad["max_mismatch_retaining_norm_5"] is None
    for v in scores.values():
        assert v["exponentiated_fit_control"]["norm_at_phase_profiled_fit"] <= v["phase_separation"] + 1e-7
    assert mismatch_budget(5, 100)["max_mismatch_retaining_norm_5"] is None


def test_pn_attribution_is_nested_and_conserves_the_loss(replay):
    audit = replay["track1"]["PN_power_attribution"]
    assert audit["tidal_already_free_in_original_selected_span"]
    assert audit["smallest_subset_power_drop"] > -1e-5
    ordered = audit["ordered_from_selected"]
    assert ordered["5PN_tidal_shape"]["absorbed_squared_norm"] == 0
    assert ordered["2PN"]["absorbed_squared_norm"] == pytest.approx(5.56972, abs=5e-4)
    assert sum(v["absorbed_squared_norm"] for v in ordered.values()) == pytest.approx(
        audit["selected_at_zero_gap"]**2 - audit["broad_at_zero_gap"]**2
    )
    shapley = audit["shapley_from_untied_tidal_seed"]
    assert shapley["5PN_tidal_shape"] == pytest.approx(6.3344, abs=5e-4)
    assert sum(shapley.values()) == pytest.approx(audit["shapley_seed_squared_norm"] - audit["broad_at_zero_gap"]**2)


def test_extended_configurations_and_fisher_penalties(replay):
    control = replay["numerical_and_mode_checks"]
    assert control["33_frequency_source_hz"] == 15.0
    assert control["33_face_on_amplitude"] == 0
    assert control["33_tensor_norm_at_60_deg"] == pytest.approx(163.1484)
    assert control["ET_LF_tensor_norm_2_to_10_hz"] == pytest.approx(767.7190)
    assert control["f0_derivative_relative_norm_difference"] < 5e-4
    scores = replay["track1"]["separation_and_mismatch"]
    assert scores["physical_33_and_EOS"]["phase_separation"] > scores["physical_only_22"]["phase_separation"]
    assert scores["ET_LF_selected_PN"]["phase_separation"] > 14.5
    assert scores["ET_LF_33_EOS_broad_ground_PN_with_environment"]["phase_separation"] < 5
    shifted = replay["track1"]["external_eos_measured_center_control"]
    assert shifted["physical_33_and_EOS"]["fixed_law_residual_norm"] < 1
    assert shifted["ET_LF_33_EOS_broad_ground_PN_with_environment"]["delta_chi_squared"] < 25
    fisher = {k: v["marginalized_A"] for k, v in replay["track2"]["fisher"].items()}
    assert fisher["selected_fixed_f0"]["sigma_R"] == pytest.approx(0.09128003)
    assert fisher["selected_free_f0"]["sigma_R"] > fisher["selected_fixed_f0"]["sigma_R"]
    assert fisher["broad_fixed_f0"]["sigma_R"] == pytest.approx(0.5777844, rel=3e-5)
    assert fisher["ET_LF_33_EOS_selected_free_f0"]["sigma_R"] == pytest.approx(0.04192561)
    assert fisher["ET_LF_33_EOS_broad_fixed_f0"]["sigma_R"] > 0.35
    for case in fisher.values():
        assert case["sigma_kappa"] == pytest.approx(case["sigma_R"] / 2)


def test_relative_strength_controls_and_existing_event_scale(replay):
    half, equal, twice = replay["track2"]["ratio_alternatives"]
    assert [p["R"] for p in (half, equal, twice)] == [0.5, 1.0, 2.0]
    assert [p["kappa"] for p in (half, equal, twice)] == pytest.approx([1/3, 0, -1/3])
    for choice, norm in zip((half, equal, twice), (5.61564, 11.23128, 22.46257), strict=True):
        assert choice["selected_one_scalar"]["phase_norm"] == pytest.approx(norm, abs=1e-4)
        assert choice["broad_one_scalar"]["phase_norm"] < 5
        assert choice["GW230529_scale_check"]["fraction_of_published_8e_minus5"] < 0.023


def test_soft_portal_has_a_shift_and_permits_ratio_changes(replay):
    for p in replay["track3_EFT_checks"]:
        n, epsilon = p["N"], p["sector_basis_off_diagonal_kinetic"]
        assert p["diagonal_shift_mass_residual_norm"] < 1e-13
        assert p["ratio"] == pytest.approx((n - 1) * (1 + (n - 1) * epsilon) / (1 - epsilon))
    assert portal_spectrum(2, 0)["ratio"] == pytest.approx(1)
    assert portal_spectrum(3, 0)["ratio"] == pytest.approx(2)
    assert portal_spectrum(3, 0.1)["ratio"] == pytest.approx(8/3)
    with pytest.raises(ValueError, match="positive"):
        portal_spectrum(3, -0.5)


def test_replay_matches_archived_primary_outputs(replay):
    archived = json.loads((HERE / "data/three_track_audit.json").read_text())
    for name, values in replay["track1"]["separation_and_mismatch"].items():
        old = archived["track1"]["separation_and_mismatch"][name]
        for field in ("phase_separation", "max_mismatch_below_full_separation"):
            assert values[field] == pytest.approx(old[field], rel=5e-5, abs=0)
    for name, values in replay["track2"]["fisher"].items():
        for precision, fields in values.items():
            assert fields["sigma_R"] == pytest.approx(archived["track2"]["fisher"][name][precision]["sigma_R"], rel=5e-5)
