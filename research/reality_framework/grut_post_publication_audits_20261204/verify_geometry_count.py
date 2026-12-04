"""Check the deterministic thin-shell partition on every five-vertex graph."""

from fractions import Fraction
from itertools import combinations
import json


def ball(neighbors, v, radius, active):
    reached = {v}
    for _ in range(radius):
        reached |= {w for u in reached for w in neighbors[u] if w in active}
    return reached


def thin_shell_partition(neighbors, active, radius, max_ball, epsilon):
    assert (1 + epsilon)**radius > max_ball
    assert all(len(ball(neighbors, v, radius, active)) <= max_ball for v in active)
    blocks = []
    remaining = active.copy()
    while remaining:
        center = min(remaining)
        for r in range(radius):
            block = ball(neighbors, center, r, remaining)
            shell = ball(neighbors, center, r + 1, remaining) - block
            if len(shell) <= epsilon * len(block):
                blocks.append(block)
                remaining -= block
                break
        else:
            raise AssertionError("Missing thin shell")
    return blocks


def check():
    n = 5
    vertices = set(range(n))
    pairs = tuple(combinations(range(n), 2))
    settings = 0
    nonzero_cuts = 0
    for bits in range(1 << len(pairs)):
        edges = {edge for i, edge in enumerate(pairs) if bits & (1 << i)}
        neighbors = [{b if a == v else a for a, b in edges if v in (a, b)} for v in vertices]
        degree = max(map(len, neighbors))
        for active in (vertices, vertices - {0}):
            for radius in (1, 2, 3, 4):
                max_ball = max(len(ball(neighbors, v, radius, vertices)) for v in active)
                for epsilon in (Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)):
                    if (1 + epsilon)**radius <= max_ball:
                        continue
                    blocks = thin_shell_partition(neighbors, active, radius, max_ball, epsilon)
                    labels = {v: i for i, block in enumerate(blocks) for v in block}
                    assert set(labels) == active
                    assert sum(map(len, blocks)) == len(active)
                    assert max(map(len, blocks)) <= max_ball
                    cut = sum(u in active and v in active and labels[u] != labels[v] for u, v in edges)
                    assert cut <= degree * epsilon * len(active)
                    nonzero_cuts += bool(cut)
                    settings += 1
    assert (settings, nonzero_cuts) == (20616, 17712)
    return {"graphs": 1 << len(pairs), "admissible_settings": settings, "nonzero_cuts": nonzero_cuts}


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, sort_keys=True))
