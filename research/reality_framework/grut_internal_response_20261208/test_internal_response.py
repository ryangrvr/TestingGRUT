"""Regression checks for the internal geometry and stress experiment."""

import unittest

import numpy as np

from internal_response import recover_kinetic, run


class InternalResponseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = run()

    def test_static_records_recover_the_graph_but_not_the_signal_law(self):
        graph = self.report["coordinate_free_graph_calibration"]
        self.assertEqual(graph["recovered_edges"], 6)
        self.assertLess(graph["maximum_graph_operator_reconstruction_error"], 1e-11)
        self.assertLess(graph["maximum_common_position_covariance_error"], 1e-11)
        self.assertLess(graph["maximum_common_momentum_covariance_error"], 1e-11)
        self.assertGreater(graph["maximum_frequency_difference"], 1)

    def test_reciprocity_calibrates_kinetics_and_detects_inconsistent_cycles(self):
        graph = self.report["coordinate_free_graph_calibration"]
        self.assertLess(graph["kinetic_up_to_one_unit_reconstruction_error"], 1e-11)
        self.assertLess(graph["independent_record_unit_control_error"], 1e-11)
        disagreeing_cycle = np.array([[1, 0.2, 0.3], [0.2, 1, 0.4], [0.31, 0.4, 1]])
        with self.assertRaisesRegex(ValueError, "cycle"):
            recover_kinetic(disagreeing_cycle)

    def test_acoustic_and_cubic_modes_have_matched_onsite_records(self):
        finest = self.report["static_record_ambiguity_and_stress"][-1]
        self.assertAlmostEqual(finest["on_site_impulse_A"], finest["on_site_impulse_B"])
        self.assertAlmostEqual(finest["frequency_ratio_mode_two_to_one_A"], 2, places=5)
        self.assertAlmostEqual(finest["frequency_ratio_mode_two_to_one_B"], 8, places=4)
        self.assertAlmostEqual(finest["bond_force_ratio_B_to_A"], 4, places=5)

    def test_local_record_window_recovers_bond_operator_within_bound(self):
        windows = self.report["geometry_recovery_from_restricted_momentum_records"]
        for window in windows:
            self.assertLess(window["maximum_two_site_geometry_error"], window["analytic_tail_bound"])
        self.assertLess(windows[-1]["maximum_two_site_geometry_error"], 2e-6)

    def test_internal_kinetic_calibration_predicts_held_out_backreaction(self):
        for row in self.report["autonomous_triangle"]:
            calibration = row["calibration"]
            replay = row["autonomous_replay"]
            predicted = calibration["predicted_difference_in_bond_acceleration_one_quantum_minus_vacuum"]
            self.assertAlmostEqual(calibration["inferred_fraction"], row["fraction"], places=8)
            self.assertAlmostEqual(calibration["inferred_extra_coupling"], row["extra_coupling"], places=8)
            self.assertAlmostEqual(calibration["held_out_positive_offset_impulse_error"], 0, places=10)
            self.assertAlmostEqual(predicted, replay["acceleration_difference"], places=8)
            self.assertLess(row["maximum_bond_mean_cutoff_difference"], 2e-7)
            early = replay["joint_mean_record_curve"][0]["bond_difference_per_reference_displacement"]
            self.assertLess(abs(early - predicted), 8e-6)

    def test_matching_one_geometry_cannot_calibrate_stress(self):
        baseline, alternate = self.report["autonomous_triangle"][2:]
        base = baseline["calibration"]["relative_impulse_readings"]
        other = alternate["calibration"]["relative_impulse_readings"]
        self.assertAlmostEqual(base[0]["relative_position_slope"], other[0]["relative_position_slope"])
        self.assertGreater(abs(base[2]["relative_position_slope"] - other[2]["relative_position_slope"]), 0.01)
        self.assertGreater(abs(
            baseline["autonomous_replay"]["acceleration_difference"]
            - alternate["autonomous_replay"]["acceleration_difference"]
        ), 0.18)

    def test_matter_difference_eliminates_geometry_only_vacuum_offset(self):
        result = self.report["geometry_only_force_control"]
        self.assertAlmostEqual(result["shift_in_vacuum_acceleration"], result["predicted_shift"], places=8)
        self.assertAlmostEqual(result["shift_in_one_quantum_minus_vacuum_acceleration"], 0, places=10)


if __name__ == "__main__":
    unittest.main()
