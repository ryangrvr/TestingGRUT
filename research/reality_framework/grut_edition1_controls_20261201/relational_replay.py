"""Deterministic finite relational counting, transport and formation checks."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement
import json
from math import comb, factorial, prod, sqrt
import platform

import numpy as np
import scipy
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply


SIZES = (4, 6, 8, 12, 16, 20, 24, 28)
TIMES = (1, 2, 4)
TOL = 1e-10


@cache
def partitions(total, minimum):
    if total == 0:
        return ((),)
    return tuple(
        (part,) + tail
        for part in range(minimum, total + 1)
        for tail in partitions(total - part, part)
    )


def shapes(n):
    return [
        (paths, cycles)
        for cycle_mass in range(n + 1)
        for cycles in partitions(cycle_mass, 3)
        for paths in partitions(n - cycle_mass, 1)
    ]


def orbit_size(n, paths, cycles):
    paths_symmetries = [
        factorial(count) * (2 if size > 1 else 1)**count
        for size, count in Counter(paths).items()
    ]
    cycles_symmetries = [
        factorial(count) * (2 * size)**count
        for size, count in Counter(cycles).items()
    ]
    return factorial(n) // prod(paths_symmetries + cycles_symmetries)


def insertions(paths, cycles):
    """Unweighted forward and reverse toggle counts per labelled graph."""
    counts = Counter(paths)
    for a, b in combinations_with_replacement(counts, 2):
        ways = comb(counts[a], 2) if a == b else counts[a] * counts[b]
        if ways == 0:
            continue
        ways *= (1 if a == 1 else 2) * (1 if b == 1 else 2)
        remaining = list(paths)
        remaining.remove(a)
        remaining.remove(b)
        reverse = (1 if a == b else 2) * (1 + remaining.count(a + b))
        target = (tuple(sorted(remaining + [a + b])), cycles)
        yield target, ways, reverse
    for size, count in counts.items():
        if size >= 3:
            remaining = list(paths)
            remaining.remove(size)
            target = (tuple(remaining), tuple(sorted(cycles + (size,))))
            yield target, count, size * (1 + cycles.count(size))


def shape_hamiltonian(n):
    graph_shapes = shapes(n)
    indices = {shape: i for i, shape in enumerate(graph_shapes)}
    weights = [orbit_size(n, *shape) for shape in graph_shapes]
    rows, cols, data = [], [], []
    for j, (paths, cycles) in enumerate(graph_shapes):
        for target, forward, reverse in insertions(paths, cycles):
            i = indices[target]
            assert weights[j] * forward == weights[i] * reverse
            coefficient = sqrt(forward * reverse / (n - 1))
            rows.extend((i, j))
            cols.extend((j, i))
            data.extend((coefficient, coefficient))
    dimension = len(graph_shapes)
    h = coo_matrix((data, (rows, cols)), shape=(dimension, dimension)).tocsr()
    return graph_shapes, h


def shape_of_labelled_graph(n, edges, mask):
    adjacency = [set() for _ in range(n)]
    for k, (a, b) in enumerate(edges):
        if mask & (1 << k):
            adjacency[a].add(b)
            adjacency[b].add(a)
    if any(len(neighbors) > 2 for neighbors in adjacency):
        return None
    remaining = set(range(n))
    paths, cycles = [], []
    while remaining:
        frontier = [remaining.pop()]
        component = []
        while frontier:
            v = frontier.pop()
            component.append(v)
            new = adjacency[v] & remaining
            remaining -= new
            frontier.extend(new)
        sizes = cycles if all(len(adjacency[v]) == 2 for v in component) else paths
        sizes.append(len(component))
    return (tuple(sorted(paths)), tuple(sorted(cycles)))


def labelled_hamiltonian(n, graph_shapes):
    edges = list(combinations(range(n), 2))
    indices = {shape: i for i, shape in enumerate(graph_shapes)}
    labelled = {
        mask: shape for mask in range(1 << len(edges))
        if (shape := shape_of_labelled_graph(n, edges, mask)) is not None
    }
    row_of = {mask: i for i, mask in enumerate(labelled)}
    rows, cols = [], []
    for mask, j in row_of.items():
        for e in range(len(edges)):
            added = mask | (1 << e)
            if added != mask and added in row_of:
                i = row_of[added]
                rows.extend((i, j))
                cols.extend((j, i))
    data = np.full(len(rows), (n - 1)**-0.5)
    dimension = len(labelled)
    h = coo_matrix((data, (rows, cols)), shape=(dimension, dimension)).tocsr()
    grades = [indices[shape] for shape in labelled.values()]
    assert Counter(grades) == {i: orbit_size(n, *shape) for i, shape in enumerate(graph_shapes)}
    return h, grades


def evolve(h, time):
    empty = np.zeros(h.shape[0])
    empty[0] = 1
    probability = np.abs(expm_multiply((-1j * time) * h, empty, traceA=0))**2
    assert abs(probability.sum() - 1) <= TOL
    return probability


def formation(n):
    graph_shapes, h = shape_hamiltonian(n)
    assert graph_shapes[0] == ((1,) * n, ())
    largest = np.array([max(paths + cycles) / n for paths, cycles in graph_shapes])
    comparisons = {}
    measurements = {}
    if n in (4, 6):
        full, grades = labelled_hamiltonian(n, graph_shapes)
    for time in TIMES:
        p = evolve(h, time)
        mean = np.dot(p, largest)
        measurements[str(time)] = {
            "mean_largest_fraction": float(mean),
            "sd_largest_fraction": float(sqrt(np.dot(p, (largest - mean)**2))),
            "probability_at_least_half": float(p[largest >= .5].sum()),
        }
        if n in (4, 6):
            reference = np.bincount(grades, weights=evolve(full, time), minlength=len(p))
            difference = np.max(np.abs(p - reference))
            assert difference <= TOL
            comparisons[str(time)] = float(difference)
    return {"N": n, "orbit_dimension": len(graph_shapes), "time": measurements,
            "labelled_check": comparisons}


@cache
def matchings(vertices):
    if not vertices:
        return ((),)
    head, *rest = vertices
    rest = tuple(rest)
    options = list(matchings(rest))
    for i, second in enumerate(rest):
        for tail in matchings(rest[:i] + rest[i + 1:]):
            options.append(((head, second),) + tail)
    return tuple(options)


def tag_shape(matching, sender=0, receiver=1):
    touched = {v for edge in matching for v in edge}
    if (sender, receiver) in matching:
        return "partners"
    return ("bound" if sender in touched else "free",
            "bound" if receiver in touched else "free")


def apply_screened(n, amplitudes):
    new = defaultdict(float)
    for (matching, source), amplitude in amplitudes.items():
        used = {v for edge in matching for v in edge}
        free = set(range(n)) - used
        kappa = (n - 1)**-0.5
        for pair in matching:
            new[(tuple(e for e in matching if e != pair), source)] += kappa * amplitude
            if source in pair:
                new[(matching, sum(pair) - source)] += amplitude
        for pair in combinations(sorted(free), 2):
            enlarged = tuple(sorted(matching + (pair,)))
            new[(enlarged, source)] += kappa * amplitude
        if source in free:
            for receiver in free - {source}:
                new[(matching, receiver)] += amplitude / (n - 1)
    return new


def state_count_and_arrival(n):
    all_matchings = matchings(tuple(range(n)))
    perfect = [g for g in all_matchings if len(g) == n // 2]
    distinct = [g for g in perfect if tag_shape(g) == ("bound", "bound")]
    target = [g for g in all_matchings if len(g) == n // 2 - 2
              and tag_shape(g) == ("free", "free")]
    assert len(distinct) == 2 * len(target)
    assert len(perfect) == factorial(n) // (2**(n // 2) * factorial(n // 2))
    assert len({len(g) for g in all_matchings}) == n // 2 + 1
    assert len({tag_shape(g) for g in perfect}) == 2

    amplitude = {(g, 0): 1 / sqrt(len(distinct)) for g in distinct}
    arrival_norms = []
    for _ in range(3):
        amplitude = apply_screened(n, amplitude)
        arrival_norms.append(sqrt(sum(weight**2 for (_, at), weight in amplitude.items() if at == 1)))
    projected = sum(amplitude[(g, 1)] for g in target) / sqrt(len(target))
    expected = 2 * sqrt(2) / (n - 1)**2
    assert max(arrival_norms[:2]) == 0
    assert abs(projected - expected) < TOL
    assert abs(arrival_norms[2] - expected) < TOL
    return {
        "N": n,
        "labelled_perfect": len(perfect),
        "unmarked_invariant_perfect": 1,
        "unmarked_invariant_partial": n // 2 + 1,
        "two_tag_invariant_perfect": 2,
        "invariant_coherent_vs_labelled_mixture_contrast": 1 - 1 / len(perfect),
        "tagged_arrival_order": 3,
        "tagged_cubic_H_power": projected,
    }


def main():
    formation_rows = [formation(n) for n in SIZES]
    gate = all(
        row["time"][str(t)]["probability_at_least_half"] >= .8
        for row in formation_rows[-3:] for t in (1, 2)
    )
    return {
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "scipy": scipy.__version__},
        "label_and_tag_controls": [state_count_and_arrival(n) for n in (4, 6, 8)],
        "capacity_two_formation": formation_rows,
        "finite_formation_gate_passed": gate,
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
