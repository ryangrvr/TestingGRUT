"""Exact labelled and permutation-reduced controls for a growing relative path."""

from itertools import combinations, permutations
from math import ceil, cosh, exp, pi, sin, sinh, sqrt
from pathlib import Path
import argparse
import json
import platform

import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.stats import binom


SIZES = (8, 16, 32, 64, 128, 256, 512)
PROBES = {"A": (1., 0.), "B": (.60, .16)}
TOLERANCE = 1e-10


def coordinates(radius):
    length = np.repeat(np.arange(radius + 1), np.arange(1, radius + 2))
    depth = np.arange(len(length)) - length * (length + 1) // 2
    return length, depth


def index(length, depth):
    return length * (length + 1) // 2 + depth


def growth_weight(radius, length):
    return sqrt((length + 1) * (radius - length)) / radius


def real_symmetric(size, rows, cols, weights):
    return coo_matrix(
        (np.concatenate((weights, weights)),
         (np.concatenate((rows, cols)), np.concatenate((cols, rows)))),
        shape=(size, size),
    ).tocsr()


def generator(radius, hops, *, cut=None, shortcuts=False):
    length, depth = coordinates(radius)
    locations = np.arange(len(length))
    upward = (length < radius) & (length + 1 != cut)
    old = locations[upward]
    m = length[upward]
    new = old + m + 1
    a = np.sqrt((m + 1) * (radius - m)) / radius
    rows, cols, values = [old], [new], [a]
    for jump, rate in enumerate(hops, 1):
        if rate:
            starts = locations[depth + jump <= length]
            rows.append(starts)
            cols.append(starts + jump)
            values.append(np.full(len(starts), rate))
    if shortcuts:
        outside_hub = depth > 0
        rows.append(locations[outside_hub] - depth[outside_hub])
        cols.append(locations[outside_hub])
        values.append(np.full(np.count_nonzero(outside_hub), 1 / sqrt(radius)))
    return real_symmetric(len(length), np.concatenate(rows), np.concatenate(cols),
                          np.concatenate(values))


def evolve(operator, start, time):
    initial = np.zeros(operator.shape[0], dtype=np.complex128)
    initial[start] = 1
    time_factor = -1j * time
    final = expm_multiply(time_factor * operator, initial,
                          traceA=time_factor * operator.diagonal().sum())
    assert abs(np.vdot(final, final).real - 1) <= TOLERANCE
    return final


def amplitude_bound(distance, duration, rates):
    """Weighted evolution bound, with a positive optimizing exponent when useful."""
    if distance <= 2 * duration * sum(j * rate for j, rate in enumerate(rates, 1)):
        return 1., 0.
    if not any(rates):
        return 0., 0.
    def derivative(mu):
        return 2 * duration * sum(j * rate * cosh(j * mu)
                                  for j, rate in enumerate(rates, 1)) - distance
    bracket = 1.
    while derivative(bracket) < 0:
        bracket *= 2
    mu = brentq(derivative, 0., bracket)
    exponent = -mu * distance + 2 * duration * sum(rate * sinh(j * mu)
                                                  for j, rate in enumerate(rates, 1))
    return exp(exponent), mu


def mature_pulse(radius, name, hops):
    length, depth = coordinates(radius)
    interior = (depth >= ceil(radius / 12)) & (depth < ceil(radius / 2))
    exterior = depth >= ceil(radius / 2)
    boundary = ceil(radius / 2)
    start = index(radius, 0)
    h = generator(radius, hops)
    window = radius / 8
    time_slots = (window / 4, window / 2, window) if radius in (16, 64) else (window,)
    measurements = []
    for time in time_slots:
        vector = evolve(h, start, time)
        distribution = np.abs(vector)**2
        limit, mu = amplitude_bound(boundary, time, hops)
        measured_exterior = float(distribution[exterior].sum())
        assert measured_exterior <= limit**2 + TOLERANCE
        measurements.append({
            "time": time, "band": float(distribution[interior].sum()),
            "exterior": measured_exterior, "exterior_bound": limit**2, "weight_mu": mu,
            "found_prefix_grade": float(distribution[length >= boundary].sum()),
        })
    cut = generator(radius, hops, cut=boundary)
    cut_final = evolve(cut, start, window)
    error = float(np.linalg.norm(vector - cut_final))
    grade_amp, _ = amplitude_bound(radius - boundary, window, ((radius + 1) / (2 * radius),))
    comparison = min(2., growth_weight(radius, boundary - 1) * window * grade_amp)
    assert error <= comparison + TOLERANCE
    measurements[-1].update({"full_cut_norm_difference": error,
                             "full_cut_norm_upper": comparison})
    return {"probe": name, "measurements": measurements}


def blank_with_probe(radius, name, hops):
    length, depth = coordinates(radius)
    final_time = pi * radius / 2
    psi = evolve(generator(radius, hops), 0, final_time)
    probabilities = np.abs(psi)**2
    long = length >= ceil(3 * radius / 4)
    return {"probe": name, "mature_probability": float(probabilities[long].sum()),
            "mean_length_fraction": float(np.dot(length / radius, probabilities)),
            "mean_relative_depth": float(np.dot(depth / radius, probabilities))}


def star_control(radius):
    _, depth = coordinates(radius)
    t = 1 / 32
    vector = evolve(generator(radius, PROBES["A"], shortcuts=True), index(radius, 0), t)
    first_order = t * sqrt((radius - ceil(radius / 2) + 1) / radius)
    full_norm = 4 + 1 / radius
    remainder = np.expm1(t * full_norm) - t * full_norm
    lower = max(0., first_order - remainder)**2
    outside = float(np.sum(np.abs(vector[depth >= ceil(radius / 2)])**2))
    assert outside + TOLERANCE >= lower
    return {"exterior": outside, "bound_below": float(lower),
            "individual_shortcut": 1 / sqrt(radius)}


def shape_formation(radius):
    shots = []
    for theta in (pi/2 - pi/12, pi/2, pi/2 + pi/12):
        time = radius * theta
        p = sin(theta)**2
        expected = binom.pmf(np.arange(radius + 1), radius, p)
        vector = evolve(generator(radius, (0., 0.)), 0, time)
        measured = np.abs(vector[np.arange(radius + 1)*(np.arange(radius + 1)+1)//2])**2
        error = float(np.max(np.abs(expected - measured)))
        assert error <= TOLERANCE
        shots.append({"angle": theta, "success": float(measured[ceil(3*radius/4):].sum()),
                      "binomial_max_error": error})
    return shots


def label_graphs(n):
    vertices = set(range(n))
    out = [None]
    for m in range(1, n - 2):
        out.extend((hub, cap, tail)
                   for hub in range(n)
                   for cap in combinations(sorted(vertices - {hub}), 2)
                   for tail in permutations(sorted(vertices - {hub, *cap}), m))
    return out


def label_projection_check(n, hops):
    radius = n - 3
    graphs = label_graphs(n)
    counts = np.bincount([0] + [len(g[2]) for g in graphs[1:]], minlength=radius + 1)
    states = [(g, x) for g in graphs for x in range(1 if g is None else len(g[2]) + 1)]
    lookup = {state: i for i, state in enumerate(states)}
    rows, cols, values = [], [], []
    grade_indices, normalizations = [], []
    for i, (g, x) in enumerate(states):
        m = 0 if g is None else len(g[2])
        grade_indices.append(index(m, x))
        normalizations.append(1 / sqrt(counts[m]))
        if m and x < m:
            hub, cap, tail = g
            parent = (hub, cap, tail[:-1]) if m > 1 else None
            rows.append(lookup[parent, x])
            cols.append(i)
            values.append(growth_weight(radius, m - 1) / sqrt(counts[m] / counts[m - 1]))
        for jump, strength in enumerate(hops, 1):
            if x + jump <= m and strength:
                rows.append(i)
                cols.append(lookup[g, x + jump])
                values.append(strength)
    full = real_symmetric(len(states), rows, cols, values)
    reduced = generator(radius, hops)
    isometry = coo_matrix((normalizations, (np.arange(len(states)), grade_indices)),
                         shape=(len(states), reduced.shape[0])).tocsr()
    discrepancy = full @ isometry - isometry @ reduced
    residual = float(np.max(np.abs(discrepancy.data), initial=0.))
    assert residual < TOLERANCE
    assert counts[1] == n * (n-1) * (n-2) * (n-3) // 2
    return {"labelled_states": len(states), "reduced_states": reduced.shape[0],
            "intertwiner_max_error": residual}


def verify_collective_cut():
    """Check the joint graph and exterior channel with coherent graph amplitudes."""
    radius, boundary = 4, 2
    length, depth = coordinates(radius)
    rng = np.random.default_rng(72419)
    vector = rng.normal(size=len(length)) + 1j * rng.normal(size=len(length))
    vector /= np.linalg.norm(vector)
    densities = []
    storage_dim = 1 + 2 * (radius + 1)
    for color in range(2):
        state = np.zeros(((radius + 1) * storage_dim, storage_dim), dtype=complex)
        for amplitude, m, x in zip(vector, length, depth):
            item = 1 + 2*x + color
            exterior, interior = (item, 0) if x >= boundary else (0, item)
            state[m*storage_dim + exterior, interior] += amplitude
        densities.append(state @ state.conj().T)
    contrast = float(np.sum(np.abs(np.linalg.eigvalsh(densities[0] - densities[1]))) / 2)
    arrival = float(np.sum(np.abs(vector[depth >= boundary])**2))
    assert abs(contrast - arrival) < TOLERANCE
    return {"coherent_graph_joint_contrast": contrast, "arrival": arrival, "seed": 72419}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", nargs="+", type=int, default=SIZES)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records = []
    for radius in args.sizes:
        data = {"R": radius, "formation": shape_formation(radius),
                "mature_probes": [mature_pulse(radius, name, hops) for name, hops in PROBES.items()],
                "active_from_blank": [blank_with_probe(radius, name, hops) for name, hops in PROBES.items()],
                "diluted_star": star_control(radius)}
        records.append(data)
        print(f"R={radius} verified", flush=True)
    large = [r for r in records if r["R"] >= 32]
    scored = {
        "mature_window": all(x["success"] >= .95 for r in large for x in r["formation"]),
        "bounded_propagation": all(p["measurements"][-1]["band"] >= .55
                                   and p["measurements"][-1]["exterior_bound"] < .01
                                   for r in large for p in r["mature_probes"]),
        "blank_active_assembly": all(p["mature_probability"] >= .8
                                     for r in large for p in r["active_from_blank"]),
        "shortcut_control": all(r["diluted_star"]["exterior"] >= 1e-4 for r in large),
    }
    output = {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
              "label_checks": {str(n): {k: label_projection_check(n, w) for k, w in PROBES.items()}
                               for n in (5, 6)},
              "exterior_channel_check": verify_collective_cut(), "radii": records,
              "declared_targets": scored}
    args.output.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
