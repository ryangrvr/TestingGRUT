"""Stationary coherent growth without a supplied instruction sequence."""

import argparse
from copy import deepcopy
import hashlib
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from development import GrowingRecords


ROOT = Path(__file__).resolve().parent


def addable(shape, base):
    # Coordinates are an exact mathematical quotient of the invariant local
    # protocol and are used only for its symmetry-reduced Hilbert space.
    strides = (1, base, base**2)
    occupied = set(shape)
    possible = {site + stride for site in shape for stride in strides} - occupied
    return [
        cell for cell in sorted(possible)
        if all((cell // stride) % base == 0 or cell - stride in occupied for stride in strides)
    ]


def reduced_model(n):
    base = n + 1
    current = [(0,)]
    all_shapes = current.copy()
    levels = [1]
    row, col, values = [], [], []
    current_offset = 0
    for size in range(1, n):
        next_shapes = {}
        next_offset = len(all_shapes)
        strength = sqrt((n - size) / n)
        for index, shape in enumerate(current):
            for cell in addable(shape, base):
                target = tuple(sorted((*shape, cell)))
                if target not in next_shapes:
                    next_shapes[target] = len(next_shapes)
                    all_shapes.append(target)
                before = current_offset + index
                after = next_offset + next_shapes[target]
                row.extend((before, after))
                col.extend((after, before))
                values.extend((strength, strength))
        current = list(next_shapes)
        current_offset = next_offset
        levels.append(len(current))
    dimension = len(all_shapes)
    hamiltonian = coo_matrix((values, (row, col)), shape=(dimension, dimension)).tocsr()
    return all_shapes, np.repeat(np.arange(1, n + 1), levels), hamiltonian, levels


def state_key(system):
    return tuple(tuple(row) for row in system.outgoing), tuple(system.active)


def verify_labeled_reduction(n=4):
    initial = GrowingRecords(n, 0)
    states = [initial]
    indices = {state_key(initial): 0}
    row, col = [], []
    for index, system in enumerate(states):
        targets = set()
        for address in system.frontier:
            site, direction = divmod(address, 3)
            for child in range(n):
                if system.active[child]:
                    continue
                changed = deepcopy(system)
                if not changed.collision(site, direction, child):
                    raise ValueError("Local growth gate mismatch")
                key = state_key(changed)
                if key not in indices:
                    indices[key] = len(states)
                    states.append(changed)
                targets.add(indices[key])
        for target in sorted(targets):
            row.extend((index, target))
            col.extend((target, index))
    dimension = len(states)
    labeled = coo_matrix(
        (np.full(len(row), 1 / sqrt(n)), (row, col)), shape=(dimension, dimension)
    ).tocsr()
    shapes, _, reduced, _ = reduced_model(n)
    indices = {shape: index for index, shape in enumerate(shapes)}
    base = n + 1
    groups = [
        indices[tuple(sorted(x + base*y + base**2*z for x, y, z in system.coordinates().values()))]
        for system in states
    ]
    counts = np.bincount(groups, minlength=len(shapes))
    embedding = np.zeros((dimension, len(shapes)))
    embedding[np.arange(dimension), groups] = 1 / np.sqrt(counts[groups])
    return {
        "labeled_dimension": dimension,
        "reduced_dimension": len(shapes),
        "isometry_error": float(np.max(abs(embedding.T @ embedding - np.eye(len(shapes))))),
        "invariant_generator_error": float(np.max(abs(labeled @ embedding - embedding @ reduced))),
    }


def sampled_interval(times, probabilities, threshold):
    longest = 0.0
    start = None
    for time, probability in zip(times, probabilities, strict=True):
        if probability >= threshold:
            if start is None:
                start = time
            longest = max(longest, time - start)
        else:
            start = None
    return longest


def replay(n):
    _, sizes, hamiltonian, levels = reduced_model(n)
    initial = np.zeros(len(sizes))
    initial[0] = 1
    times = np.linspace(0, 4 * sqrt(n), 161)
    states = expm_multiply(
        -1j * hamiltonian, initial, start=times[0], stop=times[-1], num=len(times), traceA=0.0
    )
    probability = abs(states)**2
    expected_size = probability @ sizes
    full_stock = probability[:, sizes == n].sum(axis=1)
    half_stock = probability[:, 2 * sizes >= n].sum(axis=1)
    longest = float(sampled_interval(times, full_stock, 0.5))
    late_occupation = float(full_stock[times >= 2 * sqrt(n)].mean())
    return {
        "n": n,
        "dimension": len(sizes),
        "full_shapes": levels[-1],
        "maximum_norm_error": float(np.max(abs(probability.sum(axis=1) - 1))),
        "maximum_expected_active_fraction": float(expected_size.max() / n),
        "maximum_probability_at_least_half_active": float(half_stock.max()),
        "maximum_full_stock_probability": float(full_stock.max()),
        "time_of_sampled_peak": float(times[full_stock.argmax()]),
        "longest_sampled_interval_full_probability_above_half": longest,
        "late_mean_full_stock_probability": late_occupation,
        "formation_gate": longest >= 1.0,
        "late_occupation_gate": late_occupation >= 0.5,
        "curves": [{
            "time": float(t), "mean_active_fraction": float(size / n),
            "full_stock_probability": float(full), "half_stock_probability": float(half),
        } for t, size, full, half in zip(times, expected_size, full_stock, half_stock, strict=True)],
    }


def run():
    return {
        "protocol_sha256": hashlib.sha256((ROOT / "HAMILTONIAN_PROTOCOL.md").read_bytes()).hexdigest(),
        "explicit_labeled_check": verify_labeled_reduction(),
        "tests": [replay(n) for n in (8, 12, 16)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(result, encoding="utf-8")
    else:
        print(result, end="")
