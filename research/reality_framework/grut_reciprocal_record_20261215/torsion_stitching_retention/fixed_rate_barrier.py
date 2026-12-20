"""Recorded retention at fixed local attempt rate, with barriers and finite repair."""

import argparse
import io
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.special import logsumexp
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.stats import binom


ATTEMPT = .1
SQUARE_LOSS = 7
TILE_VERTICES = 64
FRACTION_LIMIT = .01 * 3 * TILE_VERTICES / SQUARE_LOSS
SIDES = (8, 16, 32, 64)


def rates(barrier, heal):
    return ATTEMPT * np.exp(-barrier), ATTEMPT + heal


def count_limit(side):
    tiles = side**3 // TILE_VERTICES
    return tiles, (3 * TILE_VERTICES * tiles) // (100 * SQUARE_LOSS)


def survival(tiles, limit, birth, death, time):
    j = np.arange(limit + 1)
    up, down = birth * (tiles - j), death * j
    killed = diags([up[:-1], -up-down, down[1:]], [-1,0,1], format="csr")
    start = np.zeros(limit + 1)
    start[0] = 1.
    remaining = float(np.sum(expm_multiply(time * killed, start)))
    assert -1e-10 <= remaining <= 1 + 1e-10
    return np.clip(remaining,0.,1.)


def independent_case(side, barrier, heal):
    tiles, limit = count_limit(side)
    birth, death = rates(barrier, heal)
    p = birth / (birth + death)
    states = np.arange(tiles + 1)
    logstationary = binom.logpmf(states,tiles,p)
    cumulative = np.logaddexp.accumulate(logstationary)
    log_outgoing_flux = logstationary[limit] + np.log(birth * (tiles - limit))
    tail = float(logsumexp(logstationary[limit + 1:]))
    mean_time = float(logsumexp(cumulative[:limit + 1] - logstationary[:limit + 1]
                                - np.log(birth * (tiles - states[:limit + 1]))))
    log_99_lower = (np.log(.01 - np.exp(tail)) - log_outgoing_flux) if tail < np.log(.01) else None
    crossing = -np.log1p(-FRACTION_LIMIT/p) / (birth + death) if p>FRACTION_LIMIT else None
    numeric = None
    # Large log-times are reported by rigorous stationary flux and mean
    # bounds. Sparse exponential propagation is used near the crossover.
    if mean_time < np.log(150.) or log_99_lower is None:
        cap = 24.
        bound = survival(tiles,limit,birth,death,cap)
        if bound <= .99:
            root = brentq(lambda t: survival(tiles,limit,birth,death,t) - .99,
                          0.,cap,xtol=2e-8)
            numeric = round(float(root),7)
    return {
        "side": side, "tiles": tiles, "maximum_safe_number_of_flips": limit,
        "barrier_in_bath_temperature_units": barrier, "extra_repair_rate_with_continuous_supply": heal,
        "recorded_creation_rate": float(birth), "recorded_removal_rate": death,
        "equilibrium_flipped_fraction": float(p),
        "bulk_crossing_time_in_large_volume_if_above_threshold": crossing,
        "exact_log10_mean_time_to_first_threshold_crossing": mean_time / np.log(10.),
        "log10_99_percent_path_horizon_lower_bound": None if log_99_lower is None
            else float(log_99_lower / np.log(10.)),
        "log10_99_percent_path_horizon_upper_bound": float((mean_time - np.log(.99)) / np.log(10.)),
        "direct_99_percent_all_time_horizon_if_below_24": numeric,
    }


def coherent(side, barrier):
    tiles, limit = count_limit(side)
    max_flip = 4 * ATTEMPT**2 / (barrier**2 + 4 * ATTEMPT**2)
    tails = binom.logpmf(np.arange(limit + 1,tiles + 1),tiles,max_flip)
    return {
        "side":side,"energy_detuning":barrier,"worst_single_tile_snapshot_defect": max_flip,
        "log10_worst_snapshot_probability_of_more_than_one_percent_square_loss":
            min(0.,float(logsumexp(tails)/np.log(10.))) if max_flip < 1 else 0.,
        "largest_exact_graph_loss_in_a_snapshot": float(-np.expm1(tiles*np.log1p(-max_flip)))
            if max_flip < 1 else 1.,
    }


def finite_stock(barrier, heal, capacity):
    birth, _ = rates(barrier,heal)
    size = 2 * (capacity+1)
    generator = np.zeros((size,size))
    available = np.repeat(np.arange(capacity+1),2)
    start = np.zeros(size)
    start[-2] = 1
    for stock in range(capacity+1):
        a, b = 2*stock, 2*stock+1
        generator[b,a] = birth
        generator[a,a] = -birth
        generator[a,b] = ATTEMPT
        generator[b,b] = -ATTEMPT
        if stock>0:
            generator[a-2,b] = heal
            generator[b,b] -= heal
    assert np.max(abs(generator.sum(axis=0))) < 1e-15

    def law(time):
        weights = expm(time*generator) @ start
        return float(weights[1::2].sum()), float(capacity-weights@available)

    sampled = np.array([law(t)[0] for t in np.linspace(0.,2048.,321)])
    assert np.min(np.diff(sampled)) >= -1e-10 and sampled[-1]>FRACTION_LIMIT
    time = brentq(lambda t: law(t)[0]-FRACTION_LIMIT,0.,2048.,xtol=5e-10)
    return {"capacity_per_tile":capacity,"local_repair_rate_while_stock_remains":heal,
            "barrier":barrier, "threshold_crossing_time_in_thermodynamic_limit": time,
            "mean_receipts_used_per_tile_at_crossing":law(time)[1],
            "asymptotic_flipped_fraction": float(birth/(birth+ATTEMPT))}


def interacting(program, side, barrier, heal, stock, paths, horizon):
    attraction = barrier / 2
    seed = 173257 + side * 829
    cmd = [str(program),side,paths,barrier,attraction,heal,stock,horizon,seed]
    raw = subprocess.run([str(a) for a in cmd], capture_output=True, text=True, check=True).stdout
    s = np.loadtxt(io.StringIO(raw),ndmin=2)
    observed, assembled = s[:,0] >= 0, s[:,1] >= 0
    tiles, limit = count_limit(side)
    return {"side":side,"tiles":tiles,"paths":paths,"barrier":barrier,"attraction":attraction,
            "active_repair_rate":heal,"finite_repair_receipts_per_tile":stock,
            "recorded_observation_horizon":horizon,
            "all_folded_vs_clear_energy_per_tile":barrier-3*attraction,
            "maximum_safe_number_of_flips":limit,
            "observed_first_threshold_crossings":int(observed.sum()),
            "observed_first_full_two_by_two_by_two_droplets":int(assembled.sum()),
            "median_first_crossing_conditional_on_observing_one":float(np.median(s[observed,0]))
                if observed.any() else None,
            "median_first_droplet_conditional_on_observing_one":float(np.median(s[assembled,1]))
                if assembled.any() else None,
            "median_largest_defect_fraction":float(np.median(s[:,3]) / tiles),
            "median_terminal_defect_fraction":float(np.median(s[:,2]) / tiles),
            "median_repair_receipts_spent":float(np.median(s[:,4])),
            "median_minimum_work_of_repair_at_uphill_steps":float(np.median(s[:,5])),
            "median_accepted_local_transitions":float(np.median(s[:,6])),
            "median_creations_adjacent_to_another_defect":float(np.median(s[:,7]))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--program", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--fast", action="store_true")
    opts = parser.parse_args()
    # SciPy's sparse exponential can sample directions for its matrix-norm
    # estimate. This affects only step sizing, separate from the replay's
    # physical jump sampler and thermal rates.
    np.random.seed(28173)
    program = opts.program.resolve()
    elementary = [(0.,0.),(.5,0.),(1.,0.),(1.5,0.),(2.,0.),(3.,0.),(4.,0.),(6.,0.),
                  (0.,.05),(0.,.3),(.5,.1),(.5,.3),(1.,.1),(1.,.3),(2.,.3)]
    interacting_arms = [(0.,0.,0),(.5,0.,0),(1.,0.,0),(2.,0.,0),(3.,0.,0),(4.,0.,0),(6.,0.,0),
                        (.5,.3,1),(.5,.3,4),(1.,.3,4),(2.,.3,4),(3.,.3,4)]
    sizes = SIDES[:1] if opts.fast else SIDES
    result = {
        "fast_smoke_only": opts.fast,
        "local_base_attempt_rate": ATTEMPT,
        "missing_plaquette_fraction_per_switched_tile": SQUARE_LOSS/(3*TILE_VERTICES),
        "fraction_of_tiles_that_can_switch_while_keeping_one_percent_criterion": FRACTION_LIMIT,
        "independent_heat_bath_and_repair": [independent_case(side,b,h) for side in sizes for b,h in elementary],
        "coherent_off_resonant_tile_snapshots": [coherent(64,b) for b in (0.,.1,.2,.3,.4,.5,1.,2.)],
        "coherent_thermodynamic_snapshot_detuning_threshold":
            float(2*ATTEMPT*np.sqrt(1/FRACTION_LIMIT-1)),
        "independent_finite_repair_stock": [finite_stock(.5,.3,k) for k in (0,1,4,16)],
        "attractive_tiles_with_lower_folded_energy": [
            interacting(program,side,b,h,k,3 if opts.fast else 24,12. if opts.fast else 120.)
            for side in ((16,) if opts.fast else (16,32,64)) for b,h,k in interacting_arms],
    }
    opts.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
