"""Regression checks for the internal clock comparison."""

import unittest
from math import log

import sympy as sp

from clock_closure import (
    covariant_history,
    covariant_matter_bracket_residual,
    gravity_bracket_witness,
    lattice_relabeling,
    matter_clock_witness,
    quantum_relabeling,
    signal_arrivals,
    tangent_cone,
)


class ClockClosureTests(unittest.TestCase):
    def test_transverse_momentum_detects_the_extra_gravity_bracket(self):
        d, a, b, w = sp.symbols("d a b w")
        cases = gravity_bracket_witness()
        self.assertEqual(cases["transverse"][1], 0)
        self.assertEqual(cases["transverse"][0].subs({d: 3, a: 1, b: 1, w: 0}), 1)
        for _, _, residual in cases.values():
            self.assertEqual(sp.simplify(residual.subs(w, 1 / (d - 1))), 0)
        self.assertEqual(cases["longitudinal"][1], -a * b)

    def test_matter_can_share_the_cone_with_nonzero_kinetic_mixing(self):
        kinetic, gradient, matched, unmatched = matter_clock_witness()
        self.assertTrue(kinetic.is_positive_definite)
        self.assertTrue(gradient.is_positive_definite)
        self.assertEqual(kinetic[0, 1], sp.Rational(2, 5))
        self.assertEqual(matched, sp.eye(2))
        self.assertEqual(sorted(unmatched.eigenvals()), [sp.Rational(3, 5), sp.Rational(7, 5)])

    def test_nonlinear_covariant_alternative_closes_the_same_clock_bracket(self):
        self.assertEqual(covariant_matter_bracket_residual(), 0)

    def test_exact_coupled_expanding_history_matches_both_actions(self):
        history = covariant_history()
        self.assertEqual(history["einstein_residual"], sp.zeros(4))
        self.assertEqual(history["scalar_residuals"], [0, 0])
        self.assertEqual(history["on_orthogonal_background"], [0, 0, 0, 0])
        self.assertEqual(history["parallel_determinant_and_linear_variation"], [0, 0])

    def test_orthogonal_source_reveals_two_different_characteristics(self):
        cones = tangent_cone()
        self.assertEqual(cones["transverse_speeds_squared"], [sp.Rational(4, 5), 1])
        self.assertEqual(cones["longitudinal_speeds_squared"], [sp.Rational(7, 10), 1])
        self.assertTrue(cones["time_kinetic"].is_positive_definite)
        self.assertTrue(cones["longitudinal_spatial_stiffness"].is_positive_definite)

    def test_receiver_proper_time_delay(self):
        arrivals = signal_arrivals()
        self.assertEqual(arrivals["receiver_comoving_position"], log(2))
        self.assertEqual(arrivals["metric_arrival_proper_time"], 2)
        self.assertGreater(arrivals["proper_time_delay"], 0)
        self.assertLess(arrivals["proper_time_delay"], 0.1)

    def test_smooth_lattice_bracket_converges_while_sharp_defect_persists(self):
        rows = [lattice_relabeling(count) for count in (64, 128, 256, 512)]
        for first, second in zip(rows[:-1], rows[1:], strict=True):
            ratio = first["smooth_bracket_density_rms_defect"] / second["smooth_bracket_density_rms_defect"]
            self.assertTrue(3.9 < ratio < 4.1)
        for row in rows:
            self.assertAlmostEqual(row["direct_canonical_bracket_error"], 0, places=12)
            self.assertEqual(row["sharp_record_normalized_product_defect"], 2)

    def test_unitary_finite_representation_concentrates_defect_at_the_boundary(self):
        for size in (4, 8, 16, 32):
            row = quantum_relabeling(size, 2)
            self.assertEqual(row["full_top_level_closure_defect"], -(size**2))
            self.assertEqual(row["restricted_closure_defect"], 0)
            self.assertEqual(row["translation_lowering_bracket_defect"], 0)
            self.assertLessEqual(row["state_vector_error"], row["state_vector_error_bound"])
        self.assertLess(row["state_vector_error"], 0.0005)


if __name__ == "__main__":
    unittest.main()
