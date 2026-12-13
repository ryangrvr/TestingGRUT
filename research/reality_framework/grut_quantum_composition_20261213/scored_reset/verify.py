"""Verify the scored-run receiver bound and evaluate recorded-reset tolerances."""

import argparse
from fractions import Fraction
from itertools import product
import json
from math import factorial, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import linprog


REAL_BASE_CAP = 7.67
QUANTUM_CAP = 6 * sqrt(2)
DESIGN_SCORE_FLOOR = 8.06


def figure_constraints(ranks, ideal, boundaries, anchors):
    settings, outcomes = ranks.shape
    cell_count = settings * outcomes
    basis = np.eye(cell_count + boundaries, dtype=np.int64)
    cells = basis[:cell_count]
    cutoffs = basis[cell_count:]
    lower = cutoffs[ranks.ravel()] - cells
    upper = cells - cutoffs[ranks.ravel() + 1]
    ordered = cutoffs[:-1] - cutoffs[1:]
    inequalities = [lower, upper, ordered]
    limits = [Fraction(0)] * (2 * cell_count + boundaries - 1)
    for rank, (lo, hi) in zip(np.unique(ideal), anchors, strict=True):
        inequalities.append(np.stack([cutoffs[rank], -cutoffs[rank + 1]]))
        limits.extend([hi, -lo])

    all_probabilities = cells.reshape(settings, 2, 4, 2, -1)
    normalization = all_probabilities.sum(axis=(1, 2, 3))
    bob_sums = all_probabilities.sum(axis=(0, 1, 3))
    return np.concatenate(inequalities), limits, normalization, bob_sums


def certified_objective_bound(inequalities, limits, normalization, objective):
    result = linprog(
        -objective,
        A_ub=inequalities,
        b_ub=np.array(limits, dtype=float),
        A_eq=normalization,
        b_eq=np.ones(len(normalization)),
        bounds=(0, 1),
        method="highs",
    )
    if not result.success:
        raise RuntimeError(result.message)

    # Rational dual certificate including an explicit interval bound
    # on each residual coefficient. The solver only proposes multipliers.
    denominator = 10**9
    inequality_dual = np.rint(-result.ineqlin.marginals * denominator).astype(np.int64)
    inequality_dual = np.maximum(inequality_dual, 0)
    normalization_dual = np.rint(-result.eqlin.marginals * denominator).astype(np.int64)
    residual = objective * denominator - inequality_dual @ inequalities
    residual -= normalization_dual @ normalization
    weighted_limits = sum(int(weight) * limit for weight, limit in zip(inequality_dual, limits))
    residual_slack = sum(max(0, int(coefficient)) for coefficient in residual)
    numerator = weighted_limits + sum(map(int, normalization_dual)) + residual_slack
    bound = numerator / (denominator * len(normalization))
    assert float(bound) >= -result.fun / len(normalization) - 2e-12
    return bound


def collision_bound(component_caps):
    """A convex function takes its maximum at a simplex vertex."""
    vertices = []
    for free in range(4):
        remaining_caps = [value for index, value in enumerate(component_caps) if index != free]
        for endpoints in product((0, 1), repeat=3):
            fixed = [value * endpoint for value, endpoint in zip(remaining_caps, endpoints)]
            probability = 1 - sum(fixed)
            if 0 <= probability <= component_caps[free]:
                vertices.append(probability**2 + sum(x**2 for x in fixed))
    return max(vertices)


def scored_run(ranks_file):
    data = json.loads(ranks_file.read_text())
    ranks = np.array(data["setting_outcome_color_ranks"])
    ideal = np.array(data["ideal_color_ranks"])
    palette = data["palette_rgb"]
    assert ranks.shape == ideal.shape == (12, 16)
    assert len(palette) == 43 and len(set(map(tuple, palette))) == len(palette)
    assert np.all((ranks >= 0) & (ranks < len(palette)))
    assert np.all((ideal == np.unique(ideal)[0]).sum(axis=1) == 8)
    result = {}
    for name, intervals in data["ideal_anchor_intervals"].items():
        anchors = [[Fraction(limit) for limit in interval] for interval in intervals]
        ideal_values = [(1 + sign / sqrt(2)) / 16 for sign in (-1, 1)]
        assert all(float(lo) < value < float(hi) for (lo, hi), value in zip(anchors, ideal_values))
        a, b, e, objectives = figure_constraints(ranks, ideal, len(palette) + 1, anchors)
        caps = [certified_objective_bound(a, b, e, objective) for objective in objectives]
        collision = collision_bound(caps)
        traceless = sqrt(192 * float(collision))
        assert max(caps) < Fraction(".321") and traceless < 2 + 4 * sqrt(2)
        result[name] = {
            "bob_upper_bounds": [float(cap) for cap in caps],
            "bob_upper_bounds_exact": [str(cap) for cap in caps],
            "collision_probability_upper_bound_exact": str(collision),
            "traceless_receiver_upper_bound": traceless,
            "fixed_two_real_levels_upper_bound": max(2 + 4 * sqrt(2), traceless),
        }
    return {"figure_pdf_sha256": data["pdf_sha256"], **result}


def chronological_cut(left_steps, right_steps, jt):
    return sum((2 * jt)**steps / factorial(steps) for steps in (left_steps, right_steps)) / 2


def recorded_cap(drift, failure, pass_distance=0.0):
    pass_cap = min(QUANTUM_CAP, REAL_BASE_CAP + 2 * QUANTUM_CAP * (float(drift) + pass_distance))
    return (1 - failure) * pass_cap + failure * QUANTUM_CAP


def score_with_flag_mixing(baseline, theta, coherence):
    return min(QUANTUM_CAP, baseline + QUANTUM_CAP * (2 * coherence * theta + 2 * theta**2))


def mixing_threshold(baseline, coherence):
    margin = DESIGN_SCORE_FLOOR - baseline
    assert margin > 0
    return (sqrt(coherence**2 + 2 * margin / QUANTUM_CAP) - coherence) / 2


def preparation_bounds():
    drift = chronological_cut(9, 9, Fraction(1))
    assert drift == Fraction(4, 2835)
    all_sites_drift = Fraction(3, 4) * Fraction(4)**13 / factorial(13)
    failure = 0.01
    coherence = 2 * sqrt(failure * (1 - failure))
    baseline = recorded_cap(drift, failure)
    caps = {
        "17_links_cut_distance_0_01": recorded_cap(drift, failure=0, pass_distance=0.01),
        "17_links_one_half_recorded": baseline,
        "13_links_all_cells_recorded": recorded_cap(all_sites_drift, failure),
    }
    assert np.allclose(list(caps.values()), (7.863649898823, 7.701857764121, 7.813950502283), atol=8e-7, rtol=0)
    return {
        "jt": 1,
        "failure_bound": failure,
        "design_score_floor": DESIGN_SCORE_FLOOR,
        "17_link_drift_exact": str(drift),
        "13_link_all_cells_drift_exact": str(all_sites_drift),
        "caps": caps,
        "mixing_angle_threshold_coherent_flags": mixing_threshold(baseline, coherence),
        "mixing_angle_threshold_dephased_flags": mixing_threshold(baseline, 0),
        "17_link_theta_0_075_coherent_cap": score_with_flag_mixing(baseline, 0.075, coherence),
        "17_link_theta_0_14_dephased_cap": score_with_flag_mixing(baseline, 0.14, 0),
        "17_link_flag_coverage": [
            {
                "complete_cells_checked_at_one_end": count,
                "cap_preserved_flags": recorded_cap(chronological_cut(count, 18 - count, Fraction(1)), failure),
                "cap_coherent_theta_0_05": score_with_flag_mixing(
                    recorded_cap(chronological_cut(count, 18 - count, Fraction(1)), failure), 0.05, coherence
                ),
            }
            for count in (6, 7, 8, 9)
        ],
    }


def block_diagonal(matrix, split):
    result = matrix.copy()
    result[:split, split:] = 0
    result[split:, :split] = 0
    return result


def check_flag_mixing():
    # These real rotations give the linear term with a coherent failure
    # amplitude and the quadratic term when the failure amplitude is zero.
    generator = np.array([[0., -1.], [1., 0.]])
    score = np.diag([-1., 1.])
    doses = (0.01, 0.05, 0.075, 0.14)
    controls = {}
    for name, failure, dephase in (("coherent", .01, False), ("dephased", .01, True), ("certain_pass", 0., False)):
        state = np.array([sqrt(1 - failure), sqrt(failure)])
        rho = np.outer(state, state)
        if dephase:
            rho = block_diagonal(rho, 1)
        coherence = 0 if dephase else 2 * sqrt(failure * (1 - failure))
        controls[name] = []
        for dose in doses:
            rotation = expm(generator * dose)
            scored_difference = np.trace(score @ (rotation @ rho @ rotation.T - rho))
            cap = 2 * coherence * dose + 2 * dose**2
            assert scored_difference <= cap + 1e-14
            controls[name].append([dose, float(scored_difference), cap])

    # Allow arbitrary real off-block couplings in four ordered segments.
    rng = np.random.default_rng(131226)
    max_ratio = 0.
    for _ in range(100):
        split = int(rng.integers(1, 5))
        raw = rng.normal(size=(6, 6))
        rho = raw @ raw.T
        rho /= np.trace(rho)
        diag = block_diagonal(rho, split)
        coherence = np.linalg.norm(rho - diag, ord="nuc")
        evolution = np.eye(6)
        doses = rng.uniform(0, 0.1, size=4)
        for dose in doses:
            raw = rng.normal(size=(6, 6))
            skew = raw - raw.T
            off_block = skew - block_diagonal(skew, split)
            evolution = expm(dose * off_block / np.linalg.norm(off_block, ord=2)) @ evolution
        drift = np.linalg.norm(block_diagonal(evolution @ rho @ evolution.T, split) - diag, ord="nuc")
        exposure = doses.sum()
        cap = 2 * coherence * exposure + 2 * exposure**2
        assert drift <= cap + 1e-14
        max_ratio = max(max_ratio, drift / cap)
    return {"unit_score_rotation_controls": controls, "random_cases": 100, "largest_drift_to_bound": float(max_ratio)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranks", type=Path, default=Path("figure_ranks.json"))
    parser.add_argument("--output", type=Path, default=Path("results.json"))
    args = parser.parse_args()
    results = {
        "scored_run": scored_run(args.ranks),
        "preparation": preparation_bounds(),
        "flag_mixing_controls": check_flag_mixing(),
    }
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

