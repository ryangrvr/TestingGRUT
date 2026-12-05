"""Measure the pinned R2 Hamiltonians without changing their transitions."""

import argparse
from fractions import Fraction
import json
from math import ceil
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh
from sympy import Matrix, ZZ
from sympy.polys.matrices import DomainMatrix


BASELINE = Path(__file__).resolve().parents[1] / "grut_distributed_readiness_20261203"
sys.path.insert(0, str(BASELINE))
from co_transition import carrier_depth
from distributed import SEED, Controls, Rates, blank, reachable, registered_hosts


GRID = np.arange(3201) / 100
GATE = 0.10
TOLERANCES = (1e-11, 1e-9)
EXACT_HOSTS = {"diamond", "ladder", "binary_host"}


def energy_groups(values, tolerance):
    splits = np.flatnonzero(np.diff(values) > tolerance) + 1
    start = 0
    for stop in np.append(splits, len(values)):
        yield slice(start, stop)
        start = stop


def spectral_measures(values, vectors, target, tolerance):
    seed = vectors[0]
    visible = vectors[target]
    resolution = tolerance * max(1., abs(values[0]), abs(values[-1]))
    data = []
    zero = None
    for group in energy_groups(values, resolution):
        coeff = seed[group]
        weight = float(coeff @ coeff)
        image = visible[:, group]
        contribution = image @ coeff
        output = float(contribution @ contribution)
        if len(coeff) == 1:
            dark = weight if np.linalg.norm(image) <= tolerance else 0.
        else:
            _, singular, directions = np.linalg.svd(image, full_matrices=False)
            bright = directions[singular > tolerance] @ coeff
            dark = max(0., weight - float(bright @ bright))
        record = {"energy": float(np.mean(values[group])), "multiplicity": len(coeff),
                  "seed_weight": weight, "average_contribution": output, "dark_seed_weight": dark}
        data.append(record)
        if np.max(np.abs(values[group])) <= resolution:
            zero = record
    assert abs(sum(r["seed_weight"] for r in data) - 1.) < 1e-10
    average = sum(r["average_contribution"] for r in data)
    dark = sum(r["dark_seed_weight"] for r in data)
    return {"average": average, "dark_seed_weight": dark, "dark_ceiling": 1. - dark,
            "spectral_triangle_ceiling": min(1., sum(np.sqrt(r["average_contribution"])
                                                      for r in data) ** 2),
            "zero_energy": zero, "energy_groups": data}


def rational_zero_dark(sector, target):
    """Orthogonally project the seed onto the target-free, zero-energy space."""
    seed_parity = sector.distance % 2 == 0
    edges = sector.h.tocoo()
    assert np.all(seed_parity[edges.row] != seed_parity[edges.col])
    assert np.all(edges.data == np.rint(edges.data))
    allowed = np.flatnonzero(seed_parity & ~target)
    other = np.flatnonzero(~seed_parity)
    seed_index, = np.flatnonzero(allowed == 0)
    integer_block = sector.h[allowed][:, other].toarray().astype(int)
    block = DomainMatrix.from_Matrix(Matrix(integer_block), fmt="dense").convert_to(ZZ)
    _, pivots = block.rref()
    rank = len(pivots)
    if rank == 0:
        return {"seed_weight": "1", "visible_constraint_rank": 0,
                "dark_dimension_on_seed_parity": len(allowed), "all_time_ceiling_from_zero_energy_alone": "0"}
    span = block.extract(list(range(len(allowed))), list(pivots))
    seed = DomainMatrix.from_Matrix(Matrix([int(i == seed_index) for i in range(len(allowed))]),
                                     fmt="dense").convert_to(ZZ)
    numerator, denominator = (span.transpose() * span).solve_den_rref(span.transpose() * seed)
    dark_numerator = seed * denominator - span * numerator
    assert (block.transpose() * dark_numerator).is_zero_matrix
    mass = Fraction(int(dark_numerator.to_Matrix()[seed_index, 0]), int(denominator))
    assert 0 <= mass <= 1
    return {"seed_weight": str(mass), "visible_constraint_rank": rank,
            "dark_dimension_on_seed_parity": len(allowed) - rank,
            "all_time_ceiling_from_zero_energy_alone": str(1 - mass)}


def curve(values, vectors, target, times):
    amplitudes = vectors[target] * vectors[0]
    probability = np.empty(len(times))
    for start in range(0, len(times), 256):
        window = slice(start, start + 256)
        phase = np.exp(-1j * values[:, None] * times[window])
        probability[window] = np.sum(np.abs(amplitudes @ phase) ** 2, axis=0)
    return probability


def first_window(success):
    valid = np.flatnonzero(success[:-50] & success[25:-25] & success[50:])
    return None if not valid.size else [float(GRID[valid[0] + step]) for step in (0, 25, 50)]


def analyse_effect(name, host, sector, target, samples, values, vectors, exact):
    measures = [spectral_measures(values, vectors, target, tolerance) for tolerance in TOLERANCES]
    result, comparison = measures
    result["threshold_check"] = {
        "loose_energy_groups": len(comparison["energy_groups"]),
        "average_absolute_change": abs(result["average"] - comparison["average"]),
        "dark_seed_weight_absolute_change": abs(result["dark_seed_weight"] - comparison["dark_seed_weight"]),
    }
    result["target_dimension"] = int(target.sum())
    if exact:
        zero = rational_zero_dark(sector, target)
        measured = 0. if result["zero_energy"] is None else result["zero_energy"]["dark_seed_weight"]
        assert abs(float(Fraction(zero["seed_weight"])) - measured) < 1e-9
        result["rational_zero_dark"] = zero

    replay_times = np.array([t for t, _ in samples])
    check = curve(values, vectors, target, host.n * replay_times)
    differences = [abs(p - reference) for p, (_, reference) in zip(check, samples, strict=True)]
    assert max(differences) < 1e-9, (name, max(differences))
    result["archive_replay_max_absolute_difference"] = max(differences)
    result["archived_samples"] = [
        {"t_over_N": t, "probability": p, "interference_relative_to_time_average": p - result["average"]}
        for (t, _), p in zip(samples, check, strict=True)
    ]
    history = curve(values, vectors, target, host.n * GRID)
    maximum = int(np.argmax(history))
    result["sampled_maximum"] = {"t_over_N": float(GRID[maximum]), "probability": float(history[maximum])}
    assert history[maximum] <= result["dark_ceiling"] + 1e-9
    assert history[maximum] <= result["spectral_triangle_ceiling"] + 1e-9
    result["first_three_point_0p10_window"] = first_window(history >= GATE)
    return result, history


def outcomes(host, mode, archive, exact=False, rates=None):
    settings = Controls(coupled_work=mode != "separate_work", carry_output=mode == "physical_outlet")
    sector = reachable(host, blank(host), rates, settings)
    assert len(sector.states) == archive["states"]
    h = sector.h.toarray(order="F")
    values, vectors = eigh(h, lower=True, overwrite_a=True, check_finite=False)
    targets = {"acted": np.array([s.acted for s in sector.states], dtype=bool)}
    samples = {"acted": [(row["t_over_N"], row["acted"]) for row in archive["samples"]]}
    if settings.carry_output:
        depth = ceil((host.n - 1) / 10)
        targets["delivered"] = np.array([carrier_depth(host, s) >= depth for s in sector.states], dtype=bool)
        samples["delivered"] = [(row["t_over_N"], row["unconditioned_delivery"])
                                for row in archive["carrier_delivery"]["samples"]]
    analyses, histories = {}, {}
    for name, target in targets.items():
        analyses[name], histories[name] = analyse_effect(name, host, sector, target, samples[name],
                                                          values, vectors, exact)
    return {"states": len(sector.states), "vertices": host.n,
            "results": analyses}, histories["acted"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    baseline = json.loads((BASELINE / "RESULTS.json").read_text())
    coupled = json.loads((BASELINE / "CO_TRANSITION_RESULTS.json").read_text())
    hosts = registered_hosts()
    record = {"grid_t_over_N": [0, 32, 0.01], "spectral_tolerances": TOLERANCES,
              "physical_outlet": {}, "root_latch": {}, "separate_work": {}}
    shared = np.ones(len(GRID), dtype=bool)
    shared_histories = {}
    for name, host in hosts.items():
        for mode in ("physical_outlet", "root_latch"):
            source = coupled["finite_hosts"][name][mode]
            exact = name in EXACT_HOSTS and mode == "physical_outlet"
            result, history = outcomes(host, mode, source, exact)
            record[mode][name] = result
            if host.n >= 4 and mode == "physical_outlet":
                shared &= history >= GATE
                shared_histories[name] = history
            print(mode, name, result["states"], flush=True)
    window = first_window(shared)
    record["shared_shifted_0p10_actuation_window_all_nominal_N_ge_4"] = window
    if window is not None:
        samples = {name: [float(history[round(100 * ratio)]) for ratio in window]
                   for name, history in shared_histories.items()}
        record["shared_shifted_actuation_probabilities"] = samples
        record["shared_shifted_actuation_minimum"] = min(min(row) for row in samples.values())
    diamond = hosts["diamond"]
    rates = Rates.varied(diamond, np.random.default_rng(SEED))
    record["nonuniform_diamond"], _ = outcomes(diamond, "physical_outlet", coupled["fixed_nonuniform_diamond"],
                                               rates=rates)
    for name in sorted(EXACT_HOSTS):
        print("start separate_work", name, baseline["hosts"][name]["states"], flush=True)
        record["separate_work"][name], _ = outcomes(hosts[name], "separate_work", baseline["hosts"][name])
    args.output.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
