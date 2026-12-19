"""Run a dimension-independent activation rule on reciprocal peer histories."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np


def rest_cosines(rng, beta, dimension):
    exponent = 3-dimension
    if dimension==1:
        positive = (1+beta)**exponent
        negative = (1-beta)**exponent
        return np.where(rng.random(beta.shape)<positive/(positive+negative), 1., -1.)
    if exponent==0:
        return rng.uniform(-1., 1., size=beta.shape)
    shape = (dimension-1)/2
    result = np.empty_like(beta)
    pending = np.arange(len(beta))
    while len(pending):
        proposed = 2*rng.beta(shape, shape, size=len(pending))-1
        local = beta[pending]
        best = 1+np.sign(exponent)*local
        ratio = ((1+local*proposed)/best)**exponent
        accept = rng.random(len(pending))<ratio
        result[pending[accept]] = proposed[accept]
        pending = pending[~accept]
    return result


def update_gamma(rng, gamma, step, dimension):
    difference = np.sqrt((gamma-1)*(gamma+1))
    beta = np.minimum(difference/gamma, np.nextafter(1., 0.))
    first, second = rest_cosines(rng, np.tile(beta, 2), dimension).reshape(2, -1)
    if dimension>1:
        if dimension==2:
            angle = rng.choice((-1., 1.), size=len(gamma))
        else:
            shape = (dimension-2)/2
            angle = 2*rng.beta(shape, shape, size=len(gamma))-1
        perpendicular = np.sqrt((1-first*first)*(1-second*second))*angle
    else:
        perpendicular = 0.
    hyperbolic_sine, hyperbolic_cosine = np.sinh(step), np.cosh(step)
    next_gamma = (gamma*hyperbolic_cosine**2 + hyperbolic_cosine*hyperbolic_sine*difference*(first+second)
                  + hyperbolic_sine**2*(gamma*first*second-perpendicular))
    assert np.min(next_gamma)>=1-2e-14
    return np.maximum(1., next_gamma)


def measured_activity(gamma, stage):
    beta = np.sqrt(1-gamma**-2)
    distinction = (gamma-1)/(gamma+1)
    worst_hazard = (gamma**-2/(2*(1+beta)))**2
    ticks = np.ceil(np.log((stage+2)*(stage+3)/.1)/(-np.log1p(-worst_hazard)))
    return {"distinctness_and_cost": distinction*worst_hazard,
            "full_adaptive_tick_price": distinction/ticks,
            "cost_only": worst_hazard, "distinctness_only": distinction}, ticks


def walk(dimension, sample_size, stages):
    rng = np.random.default_rng(51373+dimension)
    rates_rng = np.random.default_rng(18501)
    gain = 384.
    gamma = np.ones(sample_size)
    tau = 1.
    previous = {}
    totals = {}
    intensities = {}
    checkpoints = (256, 1024, 4096, stages)
    data = []
    for stage in range(stages):
        step = np.log1p(2/tau)/2
        tau += 2/(1+np.sqrt(1+2/tau))
        weights, ticks = measured_activity(gamma, stage)
        common = rates_rng.random(sample_size)
        for name, weight in weights.items():
            rate = -np.expm1(-gain*step*weight)
            if stage==0:
                totals[name] = np.zeros(sample_size, dtype=int)
                intensities[name] = np.zeros(sample_size)
                previous[name] = 0.
            totals[name] += common<rate
            intensities[name] += rate
        gamma = update_gamma(rng, gamma, step, dimension)
        if stage+1 in checkpoints:
            interval = {name: float(np.mean(totals[name])-previous[name]) for name in totals}
            data.append({"stages": stage+1, "proper_cost": float(tau),
                         "median_rapidity": float(np.median(np.arccosh(gamma))),
                         "median_adaptive_ticks": float(np.median(ticks)),
                         "mean_cumulative_activations": {name: float(np.mean(value))
                                                        for name, value in totals.items()},
                         "mean_integrated_activation_probabilities": {
                             name: float(np.mean(value)) for name, value in intensities.items()},
                         "mean_activations_since_last_checkpoint": interval})
            for name in totals:
                previous[name] = float(np.mean(totals[name]))
    print(f"d={dimension}, final median rapidity {data[-1]['median_rapidity']:.6g}",
          file=sys.stderr, flush=True)
    return {"dimension": dimension, "pairs": sample_size, "activation_rate_scale": gain,
            "direct_stationary_draws": True, "checkpoints": data}


def matched_drift_checks():
    rng = np.random.default_rng(731)
    beta = .68
    sample = 100_000
    rows = []
    for dimension in (1, 2, 3, 4, 5, 6):
        observed = float(np.mean(rest_cosines(rng, np.full(sample, beta), dimension)))
        if dimension<=3:
            target = {1: 2*beta/(1+beta**2), 2: beta/2, 3: 0.}[dimension]
            assert abs(observed-target)<.008
        else:
            target = None
            assert observed<0
        rows.append({"dimension": dimension, "mean_rest_cosine_away": observed,
                     "direct_closed_form": target})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=int, default=1024)
    parser.add_argument("--stages", type=int, default=16384)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.stages<=4096 or args.pairs<64:
        parser.error("Use more than 4,096 stages and at least 64 pairs for the scored comparisons")
    results = {"direction_controls": matched_drift_checks(),
               "growth": [walk(d, args.pairs, args.stages) for d in (1, 2, 3, 4, 5, 6)]}
    last = {row["dimension"]: row["checkpoints"][-1] for row in results["growth"]}
    for law in ("distinctness_and_cost", "full_adaptive_tick_price"):
        score = {d: row["mean_activations_since_last_checkpoint"][law] for d, row in last.items()}
        assert score[3]>max(score[d] for d in score if d!=3)
    assert last[5]["mean_activations_since_last_checkpoint"]["cost_only"] > \
        last[3]["mean_activations_since_last_checkpoint"]["cost_only"]
    assert last[2]["mean_activations_since_last_checkpoint"]["distinctness_only"] > \
        last[3]["mean_activations_since_last_checkpoint"]["distinctness_only"]
    args.output.write_text(json.dumps(results, indent=2)+"\n")


if __name__ == "__main__":
    main()
