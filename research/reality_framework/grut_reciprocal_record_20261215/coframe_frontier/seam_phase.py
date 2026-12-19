"""Certified tail budgets and empirical gain-by-maturity percolation map."""

import argparse
from collections import deque
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.stats import beta


GATES = np.array([1000, 2048, 4096, 8192, 16384, 32768, 65536, 100000])
GAINS = np.array([384., 3072., 6144., 9216., 12288., 16384., 24576.])
HORIZONS = [10**7, 10**8, 10**9, 10**10, None]
DIMENSIONS = (2, 3, 4)
MIXING_ALLOWANCE = .01


def interval(count, paths, alpha):
    lower = 0. if count == 0 else beta.ppf(alpha, count, paths-count+1)
    upper = 1. if count == paths else beta.ppf(1-alpha, count+1, paths-count)
    return float(lower), float(upper)


def ideal_tail_bounds(stages, d2_inverse_fourth_upper):
    tau, fourth = 1., 0.
    for _ in range(stages):
        next_tau = tau+2/(1+np.sqrt(1+2/tau))
        # Semicircle identity in four dimensions: b sinh D = -(Gamma-1)/2.
        fourth = (1-(tau-.25)/next_tau**2)*fourth+1/next_tau**2
        tau = next_tau
    floor = 2/(1+np.sqrt(1+2/tau))
    step = np.log1p(2/tau)/2
    h = np.log((stages+2.)*(stages+3.)/.01)
    square_tail = 1/tau**2+1/(floor*tau)
    remainder = 10*np.exp(12*step)*(np.expm1(2*step)/step)**2
    outgoing = (d2_inverse_fourth_upper+remainder*square_tail)/(12*h)
    ampl = np.exp(step+3/(4*floor*tau))
    inward = np.log(4/3)/(2*h)*ampl*(tau*fourth+1/floor)/tau
    return {"tau_start": float(tau), "d4_mean_excess_upper_bound": float(fourth),
            "d2_mean_inverse_fourth_upper_bound": d2_inverse_fourth_upper,
            "d2_integrated_price_tail": float(outgoing), "d4_integrated_price_tail": float(inward)}


def load_paths(directory):
    raw = {d: np.loadtxt(directory/f"d{d}.txt") for d in DIMENSIONS}
    assert all(v.ndim==2 and v.shape[1]==1+len(GATES)+len(HORIZONS) for v in raw.values())
    assert len({len(v) for v in raw.values()})==1
    targets = {d: np.random.default_rng(2761+d).exponential(size=len(v)) for d, v in raw.items()}
    return raw, targets


def escape_trials(probability, dimension, trials, rng):
    """Independent bond explorations, paired across the scored radii only."""
    radii = (3, 5, 8, 12)
    origin = (0,)*dimension
    increments = np.vstack((np.eye(dimension, dtype=int), -np.eye(dimension, dtype=int))).tolist()
    latest = []
    for _ in range(trials):
        cluster, sampled = {origin}, set()
        queue = deque([origin])
        reached = 0
        while queue and reached<max(radii):
            x = queue.popleft()
            for delta in increments:
                y = tuple(a+b for a, b in zip(x, delta))
                if y in cluster:
                    continue
                link = (x, y) if x<y else (y, x)
                if link in sampled:
                    continue
                sampled.add(link)
                if rng.random()<probability:
                    cluster.add(y)
                    queue.append(y)
                    reached = max(reached, max(map(abs, y)))
        latest.append(reached)
    return [{"boundary_distance": r, "hits": sum(n>=r for n in latest), "trials": trials} for r in radii]


def fast_front_control(probability, fast_ticks):
    side = 51
    dimensions = (side,)*3
    total = side**3
    coords = np.column_stack(np.unravel_index(np.arange(total), dimensions))
    center = int(np.ravel_multi_index((side//2,)*3, dimensions))
    ends = []
    for direction, axis in enumerate(np.eye(3,dtype=int)):
        start = np.flatnonzero(coords[:,direction]<side-1)
        target = np.ravel_multi_index((coords[start]+axis).T,dimensions)
        ends.append((start,target))
    a, b = np.concatenate(ends,axis=1)
    radius = np.array([4,8,12,16,20,24])
    rng = np.random.default_rng(171510)
    rows = []
    for _ in range(16):
        keep = rng.random(len(a))<probability
        graph = coo_matrix((np.ones(np.sum(keep)),(a[keep],b[keep])),
                           shape=(total,total)).tocsr()
        distance = dijkstra(graph,directed=False,indices=center,unweighted=True,limit=float(radius[-1]))
        rows.append([int(np.sum(distance<=r)) for r in radius])
    volume = np.median(rows,axis=0)
    slope = np.polyfit(np.log(radius[1:]),np.log(volume[1:]),1)[0]
    return {"side": side, "replicates": len(rows), "open_edge_probability": probability,
            "time_per_open_edge": fast_ticks, "graph_distance_budgets": radius.tolist(),
            "median_records": volume.tolist(), "finite_log_volume_slope": float(slope)}


def scan(directory, stages):
    raw, thresholds = load_paths(directory)
    paths = len(raw[2])
    estimates = {}
    # Bonferroni across both ends of each cell and the d=2 tail test.
    cells = len(DIMENSIONS)*len(GATES)*len(GAINS)*len(HORIZONS)+1
    alpha = .01/(2*cells)
    endpoint = raw[2][:, 0]**-4
    count = int(np.sum(np.random.default_rng(4813).random(paths)<endpoint))
    _, upper = interval(count, paths, alpha)
    tails = ideal_tail_bounds(stages, upper)
    records = []
    cert = []
    for i, gate in enumerate(GATES):
        for gain in GAINS:
            arms = {}
            for d in DIMENSIONS:
                before = raw[d][:, 1+i]
                readings = []
                for j, horizon in enumerate(HORIZONS):
                    mass = gain*np.maximum(0., raw[d][:, 1+len(GATES)+j]-before)
                    hits = int(np.sum(thresholds[d]<=mass))
                    low, high = interval(hits, paths, alpha)
                    readings.append({"ticks": horizon, "expected_pass_estimate": float(np.mean(-np.expm1(-mass))),
                                     "bernoulli_passes": hits, "ideal_probability_interval": [low, high]})
                if d!=3:
                    tail = gain*tails[f"d{d}_integrated_price_tail"]
                    arms[str(d)] = {"finite_windows": readings,
                                    "finite_clock_ever_pass_upper_bound": min(1., readings[-1]["ideal_probability_interval"][1]+tail+MIXING_ALLOWANCE)}
                else:
                    arms[str(d)] = {"finite_windows": readings}
            row = {"maturity": int(gate), "gain": float(gain), "dimensions": arms}
            records.append(row)
            estimates[int(gate), float(gain)] = row
            thickness = max(3*arms["2"]["finite_clock_ever_pass_upper_bound"], 7*arms["4"]["finite_clock_ever_pass_upper_bound"])
            valid = [r for r in arms["3"]["finite_windows"][:-1] if r["ideal_probability_interval"][0]-MIXING_ALLOWANCE>.5]
            if thickness<1 and valid:
                cert.append({"maturity": int(gate), "gain": float(gain),
                             "fast_ticks": valid[0]["ticks"],
                             "d3_finite_clock_fast_probability_lower_bound": valid[0]["ideal_probability_interval"][0]-MIXING_ALLOWANCE,
                             "d2_ever_upper_bound": arms["2"]["finite_clock_ever_pass_upper_bound"],
                             "d4_ever_upper_bound": arms["4"]["finite_clock_ever_pass_upper_bound"]})
    preferred = next((row for row in cert if row["maturity"]==8192 and row["gain"]==12288.), None)
    if preferred is None and cert:
        preferred = min(cert, key=lambda q: (q["fast_ticks"], abs(q["gain"]-12288), q["maturity"]))
    escape = []
    if preferred is not None:
        for maturity in (4096, 8192, 16384, 32768):
            arm = estimates[maturity, preferred["gain"]]["dimensions"]["4"]
            point = arm["finite_windows"][-1]["expected_pass_estimate"]
            upper_p = arm["finite_clock_ever_pass_upper_bound"]
            rows = escape_trials(point, 4, 4096, np.random.default_rng(1772+maturity))
            for row in rows:
                exponent = row["boundary_distance"]
                row["all_time_union_bound"] = min(1., (8/7)*(7*upper_p)**exponent)
            escape.append({"maturity": maturity, "ideal_truncated_pass_estimate": point,
                           "finite_clock_ever_pass_upper_bound": upper_p, "radii": rows})
    return {"paths_per_dimension": paths, "ideal_stages": stages, "confidence": .99,
            "d2_tail_bernoulli_count": count, "probability_tail_bounds": tails,
            "finite_clock_error_allowance": MIXING_ALLOWANCE, "windows_in_paired_ticks": HORIZONS,
            "cells": records, "certified_cells": cert, "selected_common_gain_control": preferred,
            "d4_boundary_escape": escape,
            "d3_fast_front_at_probability_lower_bound": fast_front_control(
                preferred["d3_finite_clock_fast_probability_lower_bound"],preferred["fast_ticks"])
                if preferred is not None else None}


def plot(data, destination):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    matplotlib.rcParams.update({"svg.hashsalt": "grut-seam-phase", "font.size": 10,
                                "axes.spines.top": False, "axes.spines.right": False})
    figure, (left, right) = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained")
    left.set_facecolor("#f1f4f8")
    good = data["certified_cells"]
    if good:
        scatter = left.scatter([r["maturity"] for r in good], [r["gain"] for r in good],
                               c=np.log10([r["fast_ticks"] for r in good]), s=88, cmap="viridis",
                               vmin=7, vmax=10, edgecolors="#172c43")
        bar = figure.colorbar(scatter, ax=left, ticks=[7, 8, 9, 10])
        bar.set_label("Fast-link time, log₁₀ paired ticks")
    else:
        left.text(0.5, 0.5, "No certified grid points", ha="center", transform=left.transAxes)
    left.set(xscale="log", xlabel="Local maturity stages", ylabel="Common gain",
             title="Certified percolation strip", xlim=(800, 120000), ylim=(0, 26200))
    chosen = data["selected_common_gain_control"]
    if chosen:
        gain = chosen["gain"]
        rows = [r for r in data["cells"] if r["gain"]==gain]
        for d, color in (("2", "#a32946"), ("3", "#217a72"), ("4", "#574a9d")):
            if d=="3":
                score = [max(0., r["dimensions"][d]["finite_windows"][3]["ideal_probability_interval"][0]-.01) for r in rows]
                label = "3D by 10¹⁰ ticks, lower bound"
            else:
                score = [r["dimensions"][d]["finite_clock_ever_pass_upper_bound"] for r in rows]
                label = f"{d}D lifetime pass, upper bound"
            right.plot([r["maturity"] for r in rows], score, "o-", color=color, label=label)
        right.axhline(.5, color="#217a72", alpha=.4, linestyle=":")
        right.axhline(1/7, color="#574a9d", alpha=.4, linestyle=":")
        right.axhline(1/3, color="#a32946", alpha=.4, linestyle=":")
        right.legend(loc="best", fontsize=8)
        right.set_title(f"Common gain {gain:,.0f}")
    right.set(xscale="log", xlabel="Local maturity stages", ylabel="Seam pass probability", ylim=(0, 1.02))
    figure.savefig(destination, metadata={"Date": None})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--stages", type=int, default=131072)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    results = scan(args.samples, args.stages)
    args.output.write_text(json.dumps(results, indent=2)+"\n")
    if args.plot:
        plot(results, args.plot)


if __name__=="__main__":
    main()
