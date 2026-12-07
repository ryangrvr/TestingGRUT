"""Regression checks for the microscopic clock comparison."""

import unittest

from pivot_clock_audit import (
    band_comparison,
    exact_live_graph_fixture,
    matched_matter_cones,
    scaling_comparison,
)


class PivotClockAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.live = exact_live_graph_fixture()

    def test_exact_live_commutator_and_physical_order_loop(self):
        live = self.live
        self.assertEqual((live["graphs"], live["dimension"]), (3507, 28056))
        self.assertEqual(live["target_unscaled_commutator"], -1 / 8)
        self.assertEqual(live["target_unscaled_commutator_with_rest_energy"], -1 / 8)
        self.assertEqual(live["target_fourth_order_probability_coefficient"], 1 / 64)
        for row in live["order_loop_replay"]:
            self.assertAlmostEqual(row["target_probability_over_duration_to_fourth"], 1 / 64, places=6)

    def test_graph_projection_and_intrinsic_range_control(self):
        live = self.live
        self.assertAlmostEqual(live["frozen_beta_one_to_two"], live["live_graph_conditioned_beta_one_to_two"])
        local = live["intrinsic_radius_three_control"]
        self.assertGreater(local["allowed_switches_from_ring"], 0)
        self.assertEqual(local["site_four_residual"], 0)
        self.assertAlmostEqual(local["graph_conditioned_beta_one_to_two"], live["frozen_beta_one_to_two"])
        uniform = live["uniform_graph_projection"]
        self.assertAlmostEqual(uniform["matter_block_error_against_complete_graph"], 0)
        self.assertAlmostEqual(uniform["nonuniform_matter_gap_at_unit_hopping"], 16 / 7)

    def test_calibration_cannot_remove_probe_dependence(self):
        finest = band_comparison()[-1]
        self.assertAlmostEqual(finest["beta_ratio_held_out_to_calibration"], 10 / 3, places=2)
        self.assertAlmostEqual(finest["minimax_relative_error_of_one_beta"], 7 / 13, places=3)
        for expected, mode in zip((12, 40), finest["modes"], strict=True):
            self.assertLess(abs(mode["beta_particle_fixed_continuum_kinetic"] - expected), 0.04)
            self.assertLess(mode["beta_particle_unit_microscopic_rate"], 1e-6)
            self.assertAlmostEqual(mode["beta_canonical_wave_control"], 1, places=2)
            rest = mode["beta_rest_energy_control_at_mass_32"]
            self.assertLess(abs(rest - 1), 0.01)
            k = mode["incoming_angular_momentum"]
            self.assertLess(abs(rest - (1 + k * (k + 1) / 2048)), 0.001)

    def test_remote_smooth_obstruction_and_graph_freezing(self):
        rows = scaling_comparison()
        for row in rows:
            self.assertAlmostEqual(row["remote_residual_lower_bound"], row["closed_formula"], places=11)
        boundary = [row for row in rows if row["exchange_rate_power"] == 1.5]
        for row in boundary:
            self.assertAlmostEqual(row["remote_residual_lower_bound"], boundary[0]["closed_formula"])
        fixed_geometry_scale = [row for row in rows if row["exchange_rate_power"] == 2]
        self.assertLess(fixed_geometry_scale[-1]["max_graph_record_change_rate_bound"], 0.001)
        live_geometry_rate = [row for row in rows if row["exchange_rate_power"] == 1]
        self.assertAlmostEqual(
            live_geometry_rate[-1]["remote_residual_lower_bound"] / live_geometry_rate[0]["remote_residual_lower_bound"],
            8,
        )

    def test_one_clock_algebra_admits_slower_and_faster_characteristics(self):
        slow, light, fast = matched_matter_cones()
        self.assertAlmostEqual(slow["fractional_change_in_emission_to_arrival_interval"], 0.035204279146395)
        self.assertEqual(light["arrival_proper_time"], 2)
        self.assertAlmostEqual(fast["arrival_proper_time"], 1.9595336776305645)
        self.assertEqual(fast["longitudinal_speed_squared_at_emission"], 1.5)


if __name__ == "__main__":
    unittest.main()
