"""Checks against local operations, independent counts and recorded trajectories."""

import itertools
import json
from math import isqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from development import GrowingRecords, cubic_return_moment, one_growth
from formation_analysis import cube_ball, entropy_bound, exact_energy_counts, prime_geometry
from recorded_growth import verify_ages
from unitary_growth import verify_labeled_reduction


ROOT = Path(__file__).resolve().parent


class OrganizationTests(unittest.TestCase):
    def test_micro_operations_preserve_energy_and_are_reversible(self):
        with TemporaryDirectory() as temporary:
            engine = Path(temporary) / "engine"
            subprocess.run(
                ["g++", "-std=c++17", "-O3", str(ROOT / "formation_engine.cpp"), "-o", str(engine)],
                check=True,
            )
            result = subprocess.run([str(engine), "--self-test"], check=True, capture_output=True, text=True)
        self.assertIn("4000 reversible operations verified", result.stdout)

    def test_exact_three_site_count_against_raw_permutations(self):
        histogram = [0] * 10
        for triple in itertools.product(list(itertools.permutations(range(3))), repeat=3):
            reached = {0}
            while True:
                expanded = reached | {p[site] for site in reached for p in triple}
                if expanded == reached:
                    break
                reached = expanded
            if len(reached) != 3:
                continue
            energy = sum(a[b[site]] != b[a[site]] for a, b in itertools.combinations(triple, 2) for site in range(3))
            histogram[energy] += 1
        self.assertEqual(histogram, exact_energy_counts(3)["connected_graph_count_by_defect"])

    def test_ball_count_and_growing_zero_defect_families(self):
        for radius in range(6):
            points = itertools.product(range(-radius, radius + 1), repeat=3)
            self.assertEqual(cube_ball(radius), sum(sum(map(abs, point)) <= radius for point in points))
        for n in (11, 23, 47, 97):
            result = prime_geometry(n)
            self.assertEqual(result["kernels"], n * n + n + 1)
        self.assertGreater(entropy_bound(1000003)["necessary_slots_per_site_for_half_target_probability"], 256)

    def test_local_development_gate_and_its_inverse(self):
        system = GrowingRecords(64, 17)
        random = np.random.default_rng(7186)
        unused = [site for site in range(64) if site != 17]
        for _ in range(40):
            old_outgoing = [row.copy() for row in system.outgoing]
            old_incoming = [row.copy() for row in system.incoming]
            old_flags = [row.copy() for row in system.boundary]
            old_frontier = set(system.frontier)
            site, direction = divmod(system.frontier[int(random.integers(len(system.frontier)))], 3)
            child = unused.pop()
            self.assertIs(system.collision(site, direction, child), True)
            system.verify_frontier()
            system.coordinates()
            self.assertIs(system.collision(site, direction, child, occupied=True), False)
            self.assertEqual(system.outgoing, old_outgoing)
            self.assertEqual(system.incoming, old_incoming)
            self.assertEqual(system.boundary, old_flags)
            self.assertEqual(set(system.frontier), old_frontier)
            self.assertIs(system.collision(site, direction, child), True)

    def test_developed_charts_and_hopping_response(self):
        archived = json.loads((ROOT / "development_results.json").read_text())
        self.assertEqual(one_growth(64, 0), archived["trials"][0])
        for row in archived["trials"]:
            self.assertEqual(row["deposited_energy_quanta"] + row["remaining_energy_quanta"], row["n"] - 1)
            self.assertEqual(row["checked_return_moments"], [
                cubic_return_moment(index) for index in range(2 * row["maximum_complete_cubic_radius"] + 1)
            ])
        self.assertTrue(archived["all_completed_gate"])

    def test_stationary_generator_and_recorded_history_reductions(self):
        self.assertLess(verify_labeled_reduction()["invariant_generator_error"], 1e-12)
        self.assertLess(verify_ages()["maximum_shape_probability_discrepancy"], 1e-12)
        original = json.loads((ROOT / "unitary_results.json").read_text())
        for case in original["tests"]:
            self.assertLess(case["maximum_norm_error"], 1e-12)
            self.assertEqual(case["late_occupation_gate"], case["late_mean_full_stock_probability"] >= 0.5)
        retained = json.loads((ROOT / "record_results.json").read_text())
        for case in retained["cases"]:
            self.assertLess(case["maximum_evolution_normalization_error"], 1e-10)
            self.assertLess(case["largest_decrease_in_full_stock_probability"], 1e-10)
            self.assertTrue(case["formation_gate"])
            self.assertTrue(case["retention_gate"])

    def test_registered_primes_and_failed_disorder_gates_preserved(self):
        recorded = json.loads((ROOT / "results.json").read_text())
        for row in recorded["scalable_geometry_bound"]:
            n = row["prime"]
            self.assertTrue(all(n % d for d in range(2, isqrt(n) + 1)))
        self.assertEqual(len(recorded["case_results"]), 10)
        for case in recorded["case_results"]:
            final = case["trial_summaries"][-1]
            self.assertEqual(final["zero_defect_count"], case["final_defect_counts"].count(0))
        self.assertEqual([row["formation_pass"] for row in recorded["frozen_gates"]], [True, False, False, False, False])


if __name__ == "__main__":
    unittest.main()
