"""Cross-check the pinned spectrum, response and exact permutation reductions."""

from itertools import combinations
import json

import numpy as np
from numpy.testing import assert_allclose
import pytest

from relational_matching_audit import (
    HERE, common_gap, common_sector, fixed_vertex_sector, four_vertex_response, replay, scale_check,
)


@pytest.mark.parametrize("nodes", [4, 6])
def test_reduced_matrices_match_full_link_flips(nodes):
    edges = tuple(combinations(range(nodes), 2))
    hosts = []
    for k in range(nodes // 2 + 1):
        hosts.extend(
            pairs for pairs in combinations(edges, k) if len({v for pair in pairs for v in pair}) == 2 * k
        )
    h = np.diag([float(nodes - 2 * len(x)) for x in hosts])
    for i, left in enumerate(hosts):
        for j, right in enumerate(hosts):
            if len(set(left) ^ set(right)) == 1:
                h[i, j] = -0.01

    sizes = np.array([len(x) for x in hosts])
    busy = np.array([any(0 in edge for edge in x) for x in hosts])
    uniform = sizes[:, None] == np.arange(nodes // 2, -1, -1)
    rank = [((sizes == k) & (busy == flag)) for k in range(nodes // 2 + 1) for flag in (False, True)]
    fixed_vertex = np.column_stack([mask for mask in rank if np.any(mask)])
    for projector, block in (
        (uniform, common_sector(nodes, 0.01)),
        (fixed_vertex, fixed_vertex_sector(nodes, 0.01, 1.0)),
    ):
        if isinstance(block, tuple):
            diagonal, coupling = block
            block = np.diag(diagonal) + np.diag(coupling, -1) + np.diag(coupling, 1)
        basis = projector / np.sqrt(projector.sum(axis=0))
        assert_allclose(h @ basis, basis @ block, rtol=0, atol=2e-15)


def test_microscopic_moment_and_soft_response_are_different():
    c = four_vertex_response(0.01)
    assert c["relative_gap"] == pytest.approx(7.49924965e-9, rel=3e-7)
    assert c["first_common_gap"] == pytest.approx(1.99990004249)
    link = c["incident_links"]
    assert link["soft_residue_rank"] == 2
    assert link["common_soft_spectral_weight"] == 0
    assert link["soft_cross_to_diagonal"] == pytest.approx(-0.5, abs=2e-7)
    assert link["inverse_response_slope_cross_to_diagonal"] == pytest.approx(-0.49988753, abs=2e-7)
    assert np.diag(link["high_frequency_first_moment"])[0] > 0
    assert link["high_frequency_first_moment"][0][1] == pytest.approx(0, abs=2e-14)
    assert link["relative_soft_first_moment_cross"] < -1e-9
    assert c["saturated_matching_records"]["soft_cross_to_diagonal"] == pytest.approx(-0.5, abs=2e-7)


def test_common_and_fixed_vertex_channels_remain_gapped():
    for vertices in (4, 16, 256, 1024):
        bound = common_gap(vertices, 0.02 / np.sqrt(vertices))
        assert bound["common_sector_dimension"] == vertices // 2 + 1
        assert bound["rigorous_common_gap_lower_bound"] == pytest.approx(1.94)
        assert bound["fixed_vertex_common_gap"] >= 1.94
        assert bound["probability_of_at_least_one_missing_bond"] < 0.000051
    separate = common_gap(8, 2 * 0.4 / np.sqrt(8), vacancy_cost=2)
    assert separate["rigorous_common_gap_lower_bound"] == pytest.approx(1.6)


def test_changing_the_energy_unit_leaves_the_scale_conflict():
    a, b = four_vertex_response(0.01), four_vertex_response(0.07, vacancy_cost=7)
    assert b["relative_gap"] == pytest.approx(7 * a["relative_gap"], rel=1e-6, abs=0)
    ratio_a, ratio_b = scale_check(a), scale_check(b)
    field = "factor_above_cutoff_guideline_if_literal_identification"
    assert ratio_a[field] == pytest.approx(ratio_b[field], rel=1e-6)
    assert ratio_a[field] == pytest.approx(13973.0, rel=1e-5)


def test_primary_results_replay_from_committed_data():
    sample = replay()
    archived = json.loads((HERE / "data/relational_matching_audit.json").read_text())
    assert sample["source_revision"] == archived["source_revision"]
    for actual, old in zip(sample["four_vertices"], archived["four_vertices"], strict=True):
        assert actual["relative_gap"] == pytest.approx(old["relative_gap"], rel=1e-6, abs=0)
        assert actual["incident_links"]["inverse_response_slope_cross_to_diagonal"] == pytest.approx(
            old["incident_links"]["inverse_response_slope_cross_to_diagonal"], abs=3e-7
        )
    for actual, old in zip(sample["controlled_common_sector_scaling"], archived["controlled_common_sector_scaling"], strict=True):
        assert actual["fixed_vertex_common_gap"] == pytest.approx(old["fixed_vertex_common_gap"], abs=1e-8)
