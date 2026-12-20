"""Coherent-branching comparison with explicit chronological record costs."""

from math import ceil, comb, log2
from pathlib import Path
import argparse
import json

import numpy as np


SEED = 8013
SAMPLES = 96


def open_moment_at_two(vertices):
    return comb(vertices + 3, 3)


def vertex_moment_at_two(vertices):
    return (open_moment_at_two(vertices) - 1) / 3


def exact_port_enumeration(maximum=7):
    """Distinct choices with the same depths remain distinct recorded histories."""
    configurations = [(1, 1)]
    out = []
    for vertices in range(1, maximum + 1):
        assert len(configurations[0]) == vertices + 1
        accumulated = sum(sum(2**depth for depth in paths) for paths in configurations)
        assert accumulated == len(configurations)*open_moment_at_two(vertices)
        out.append({"M": vertices, "ranked_histories": len(configurations),
                    "expected_open_depth_moment": open_moment_at_two(vertices)})
        configurations = [slots[:i] + slots[i+1:] + (depth+1, depth+1)
                          for slots in configurations for i, depth in enumerate(slots)]
    return out


def samples(vertices, rng):
    picks = rng.integers(0, np.arange(2, vertices+1), size=(SAMPLES, vertices-1))
    target = np.empty((SAMPLES, vertices+1), dtype=np.int32)
    target[:, :2] = 1
    rows = np.arange(SAMPLES)
    totals = np.zeros(SAMPLES, dtype=np.int64)
    max_height = np.zeros(SAMPLES, dtype=np.int32)
    for offset in range(vertices-1):
        choices = picks[:, offset]
        levels = target[rows, choices]
        totals += levels
        np.maximum(max_height, levels, out=max_height)
        target[rows, choices] = levels + 1
        target[:, offset+2] = levels + 1
    h = ceil(5*log2(vertices))
    upper = vertex_moment_at_two(vertices) / 2**h
    return {"M": vertices, "samples": SAMPLES, "mean_height": float(np.mean(max_height)),
            "min_height": int(max_height.min()), "max_height": int(max_height.max()),
            "mean_depth": float(np.mean(totals / vertices)), "analytic_threshold": h,
            "analytic_tail_upper": upper, "observed_above_tail": int(np.count_nonzero(max_height >= h))}


def erase_rank_control():
    """Two counterfactual unranked parents can have a shared child."""
    parents = [(site, slot) for site in (0, 1) for slot in (0, 1)]
    children = {}
    supports = []
    for site, slot in parents:
        remaining = 1 - site
        first_link = (-1, slot, site)
        additions = [(-1, 1 - slot, remaining), (site, 0, remaining), (site, 1, remaining)]
        possibilities = [tuple(sorted((first_link, extra))) for extra in additions]
        for possibility in possibilities:
            children.setdefault(possibility, len(children))
        supports.append(possibilities)
    forward = np.zeros((len(children), len(parents)))
    for j, possibilities in enumerate(supports):
        for child in possibilities:
            forward[children[child], j] = 1 / np.sqrt(3)
    gram = forward.T @ forward
    assert np.max(np.abs(gram - np.diag(np.diag(gram)))) > 1 / 4
    assert np.allclose(np.linalg.eigvalsh(gram), [2/3, 2/3, 4/3, 4/3], rtol=0, atol=1e-12)
    return {"number_of_parents": len(parents), "distinct_children": len(children),
            "forward_gram_matrix": gram.tolist(), "gram_eigenvalues": np.linalg.eigvalsh(gram).tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    rng = np.random.default_rng(SEED)
    out = {"seed": SEED, "exact_enumeration": exact_port_enumeration(),
           "height_samples": [samples(vertices, rng) for vertices in (1024, 8192, 65536)],
           "erased_rank_overlap": erase_rank_control()}
    args.output.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
