"""Local receipt activation and parallel frontier filling on candidate charts."""

import argparse
import heapq
import json
from pathlib import Path
import sys

import numpy as np


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "native_geometry"))
from distinctness_growth import update_gamma


DIMENSIONS = (2, 3, 4)
ACTIVE_AGE = 4096
GAIN = 12288.
TOLERANCE = .01
HORIZONS = np.array([10**5, 10**6, 10**7, 10**8, 10**9, 10**10], dtype=float)


def local_certificate():
    """Explicit finite-clock per-edge bounds for the common small activation rate."""
    gain = .001
    m0 = np.log(6/TOLERANCE)
    a = np.sqrt(3.)-1
    h0 = np.log(4/3)
    cut = 32
    max_step = 1/(1+a*cut)
    ratio = np.expm1(2*max_step)/max_step
    remainder = 10*np.exp(12*max_step)*ratio**2
    square_tail = 1/(a*(1+a*(cut-1)))
    separating = h0*np.log(1+cut)/m0 + (1+remainder*square_tail)/(12*m0)
    factor = np.exp(2/a)
    bounds = []
    for d in (1, 2, 4, 5, 6):
        if d<3:
            bound = separating
        else:
            exponent = d-3
            drift = exponent/(3*d*3**exponent)
            bound = h0*(factor-1)/(4*m0*drift)
        probability = gain*bound+TOLERANCE
        assert (2*d-1)*probability<1
        bounds.append({"dimension": d, "ideal_integrated_price_upper_bound": float(bound),
                       "finite_clock_ever_activation_probability_upper_bound": float(probability),
                       "branch_count_times_probability_upper_bound": float((2*d-1)*probability)})
    return {"shared_activation_scale": gain, "tolerance_prefactor": TOLERANCE,
            "off_critical_bounds": bounds}


def seam_waits(dimension, pairs, stages):
    rng = np.random.default_rng(39429+dimension)
    hazard_rng = np.random.default_rng(4445+dimension)
    target = hazard_rng.exponential(size=pairs)
    elapsed = np.zeros(pairs)
    cumulative_early, cumulative_mature = np.zeros(pairs), np.zeros(pairs)
    early, mature = np.full(pairs, np.inf), np.full(pairs, np.inf)
    gamma, tau = np.ones(pairs), 1.
    for n in range(stages):
        rapidity = np.log1p(2/tau)/2
        tau += 2/(1+np.sqrt(1+2/tau))
        relative_beta = np.sqrt(1-gamma**-2)
        contrast = (gamma-1)/(gamma+1)
        hazard_floor = (gamma**-2/(2*(1+relative_beta)))**2
        ticks = np.ceil(np.log((n+2)*(n+3)/TOLERANCE)/(-np.log1p(-hazard_floor)))
        elapsed += ticks
        price = GAIN*rapidity*contrast/ticks
        cumulative_early += price
        winner = np.isinf(early) & (cumulative_early>=target)
        early[winner] = elapsed[winner]
        if n>=ACTIVE_AGE:
            cumulative_mature += price
            winner = np.isinf(mature) & (cumulative_mature>=target)
            mature[winner] = elapsed[winner]
        gamma = update_gamma(rng, gamma, rapidity, dimension)
    return {"restart": early, "mature_local_receipt": mature}


def lattice(side, dimension):
    shape = (side,)*dimension
    center = int(np.ravel_multi_index((side//2,)*dimension, shape))
    points = np.column_stack(np.unravel_index(np.arange(side**dimension), shape))
    incident = [[] for _ in points]
    columns = np.eye(dimension, dtype=int)
    edge_count = 0
    for axis, col in enumerate(columns):
        start = np.flatnonzero(points[:, axis]+1<side)
        end = np.ravel_multi_index((points[start]+col).T, shape)
        for i, j in zip(start, end):
            incident[i].append((int(j), edge_count))
            incident[j].append((int(i), edge_count))
            edge_count += 1
    boundary = np.any((points==0)|(points==side-1), axis=1)
    return incident, center, edge_count, boundary


def frontier(incident, center, durations, boundary):
    time = np.full(len(incident), np.inf)
    time[center] = 0.
    pending = [(0., center)]
    history = []
    first_boundary = None
    while pending:
        delay, site = heapq.heappop(pending)
        if delay!=time[site]:
            continue
        if delay>HORIZONS[-1]:
            break
        history.append(delay)
        if first_boundary is None and boundary[site]:
            first_boundary = delay
        for target, key in incident[site]:
            end = delay+durations[key]
            if end<time[target] and end<=HORIZONS[-1]:
                time[target] = end
                heapq.heappush(pending, (end, target))
    return np.searchsorted(history, HORIZONS, side="right"), first_boundary


def run(pairs, stages):
    summary = []
    for dimension in DIMENSIONS:
        observed = seam_waits(dimension, pairs, stages)
        side = {2: 41, 3: 19, 4: 11}[dimension]
        graph, center, edge_count, boundary = lattice(side, dimension)
        arms = {}
        for name, delays in observed.items():
            random = np.random.default_rng(2859+dimension)
            estimates = []
            first = []
            for _ in range(16):
                duration = delays[random.integers(pairs, size=edge_count)]
                volumes, arrival = frontier(graph, center, duration, boundary)
                estimates.append(volumes)
                first.append(arrival)
            arms[name] = {
                "empirical_seam_completion_probabilities_by_horizon": [
                    float(np.mean(delays<=limit)) for limit in HORIZONS],
                "fraction_of_sampled_seams_with_any_completion": float(np.mean(np.isfinite(delays))),
                "median_activated_vertices_in_16_grids": np.median(estimates, axis=0).tolist(),
                "grids_reaching_outer_boundary_by_horizon": [
                    int(sum(time is not None and time<=limit for time in first)) for limit in HORIZONS],
            }
        summary.append({"dimension": dimension, "side": side, "input_seam_histories": pairs,
                        "seam_stages": stages, "local_gain": GAIN, "maturity_age": ACTIVE_AGE,
                        "arms": arms})
        print(f"d={dimension} {arms['mature_local_receipt']['median_activated_vertices_in_16_grids'][-1]:.4g} "
              f"matured-grid records at the last horizon", file=sys.stderr, flush=True)
    return {"horizons_in_paired_frontier_ticks": HORIZONS.tolist(),
            "small_gain_percolation_certificate": local_certificate(), "frontier_replay": summary}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=int, default=2048)
    parser.add_argument("--stages", type=int, default=16384)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.pairs<64 or args.stages<=ACTIVE_AGE:
        parser.error("The replay needs at least 64 pairs through an age above 4,096")
    args.output.write_text(json.dumps(run(args.pairs, args.stages), indent=2)+"\n")


if __name__ == "__main__":
    main()
