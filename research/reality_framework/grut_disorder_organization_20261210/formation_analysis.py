"""Exact counting, resource bounds, and replay of the frozen formation experiment."""

import argparse
import csv
import hashlib
from itertools import permutations, product
import io
import json
from math import ceil, comb, exp, factorial, lgamma, log, log2
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


ROOT = Path(__file__).resolve().parent
SIZES = (5, 11, 23, 47, 97)
SLOTS = (8, 256)
TRIALS = 32
WINDOWS = (0, 10, 100, 1000, 10000)


def cube_ball(radius):
    return (4 * radius**3 + 6 * radius**2 + 8 * radius + 3) // 3


def index_sublattices(n):
    """Index-n sublattices of Z^3 via Hermite normal forms."""
    return sum(
        b * c**2
        for c in range(1, n + 1) if n % c == 0
        for b in range(1, n // c + 1) if (n // c) % b == 0
    )


def cycle_type(permutation):
    unseen = set(range(len(permutation)))
    sizes = []
    while unseen:
        site = next(iter(unseen))
        length = 0
        while site in unseen:
            unseen.remove(site)
            site = permutation[site]
            length += 1
        sizes.append(length)
    return tuple(sorted(sizes))


def exact_energy_counts(n):
    """Count all triples; simultaneous relabeling reduces the first generator."""
    all_perms = list(permutations(range(n)))
    rows = np.array(all_perms, dtype=np.int16)
    compositions = rows[:, rows]
    defect = np.count_nonzero(compositions != compositions.transpose(1, 0, 2), axis=2)

    invariant = np.zeros(len(rows), dtype=np.uint64)
    bit = 0
    for subset in range(1, (1 << n) - 1, 2):  # proper subsets containing the root
        membership = np.array([bool(subset & (1 << site)) for site in range(n)])
        fixed = np.all(membership[rows] == membership, axis=1)
        invariant[fixed] |= np.uint64(1) << np.uint64(bit)
        bit += 1
    classes = {}
    for i, permutation in enumerate(all_perms):
        classes.setdefault(cycle_type(permutation), []).append(i)

    counts = np.zeros(3 * n + 1, dtype=np.int64)
    connected = np.zeros_like(counts)
    for indices in classes.values():
        i = indices[0]
        energy = defect + defect[i, :, None] + defect[i, None, :]
        transitive = (invariant[i] & invariant[:, None] & invariant[None, :]) == 0
        counts += len(indices) * np.bincount(energy.ravel(), minlength=len(counts))
        connected += len(indices) * np.bincount(energy[transitive], minlength=len(counts))

    expected_zero = factorial(n - 1) * index_sublattices(n)
    if counts.sum() != factorial(n)**3 or connected[0] != expected_zero:
        raise ValueError("Exact count and subgroup formula disagree")

    equilibria = []
    for slots in SLOTS:
        weighted = [
            int(number) * comb(n * slots, 3 * n - energy)
            for energy, number in enumerate(connected)
        ]
        normalization = sum(weighted)
        equilibria.append({
            "slots_per_site": slots,
            "zero_defect_probability_conditional_on_connected_sector": weighted[0] / normalization,
            "mean_defect_fraction": sum(i * weight for i, weight in enumerate(weighted)) / (3 * n * normalization),
        })
    return {
        "n": n,
        "all_graph_count_by_defect": counts.tolist(),
        "connected_graph_count_by_defect": connected.tolist(),
        "initial_uniform_connected_probability": int(connected.sum()) / int(counts.sum()),
        "connected_zero_count_by_subgroup_formula": expected_zero,
        "equilibrium": equilibria,
    }


def prime_geometry(n):
    # Projective representatives: one connected zero-energy graph orbit for
    # each homomorphism kernel. Every representative has equal labeled weight.
    axes = np.array(
        [(1, b, c) for b in range(n) for c in range(n)]
        + [(0, 1, c) for c in range(n)] + [(0, 0, 1)],
        dtype=np.int64,
    )
    maximum_radius = np.zeros(len(axes), dtype=int)
    radius = 1
    while cube_ball(radius) <= n:
        vectors = np.array([
            point for point in product(range(-radius, radius + 1), repeat=3)
            if sum(map(abs, point)) <= radius
        ])
        residues = np.sort(axes @ vectors.T % n, axis=1)
        good = np.all(np.diff(residues, axis=1) != 0, axis=1)
        maximum_radius[good] = radius
        radius += 1
    return {
        "prime": n,
        "kernels": len(axes),
        "counts_by_maximum_cubic_radius": np.bincount(maximum_radius).tolist(),
        "probability_radius_one": float(np.mean(maximum_radius >= 1)),
        "probability_radius_two": float(np.mean(maximum_radius >= 2)),
    }


def scalable_geometry_bound(n):
    radius = 0
    while 100 * (radius + 1)**3 <= n:
        radius += 1
    short_relations = (cube_ball(2 * radius) - 1) // 2
    failure_bound = short_relations * (n + 1) / (n * n + n + 1)
    return {
        "prime": n,
        "certified_radius": radius,
        "cubic_ball_volume": cube_ball(radius),
        "probability_lower_bound_at_uniform_connected_zero_defect": max(0, 1 - failure_bound),
    }


def entropy_bound(n):
    # Initial graph is uniformly random; micro-operations cannot increase the
    # largest state probability. Target connected flat graphs have E_bath=3n.
    log_graph_ratio = log(n*n + n + 1) - log(n) - 2 * lgamma(n + 1)
    necessary_slots = 3 * exp((-log(2) - log_graph_ratio) / (3 * n) - 1)
    return {
        "prime": n,
        "necessary_slots_per_site_for_half_target_probability": ceil(necessary_slots),
        "log10_probability_upper_bound_for_fixed_slots": {
            str(slots): min(0, (log_graph_ratio + 3 * n * (1 + log(slots / 3))) / log(10))
            for slots in SLOTS
        },
    }


def tape_entropy_per_tick(n, slots):
    # Independent equiprobable kind, graph direction/support/anchor/slot list,
    # or heat direction/type/anchor/two slots. Counts include unused choices.
    graph_choices_log = log2(12 * n) + sum(log2(slots - i) for i in range(8))
    # The engine draws the otherwise unused supporting type for heat as well.
    heat_choices_log = log2(12 * n) + 2 * log2(slots)
    return 1 + (graph_choices_log + heat_choices_log) / 2


def analyze_trials(raw_csv):
    records = [
        {key: int(value) for key, value in row.items()}
        for row in csv.DictReader(io.StringIO(raw_csv))
    ]
    if len(records) != len(SIZES) * len(SLOTS) * TRIALS * len(WINDOWS):
        raise ValueError("Incomplete trial ledger")
    cases = []
    gates = []
    for n, slots in product(SIZES, SLOTS):
        summaries = []
        for window in WINDOWS:
            sample = [row for row in records if (row["n"], row["slots"], row["sweep"]) == (n, slots, window)]
            if len(sample) != TRIALS:
                raise ValueError("Wrong number of trials")
            for row in sample:
                if row["defects"] + row["heat"] != 3 * n or row["root_component"] != row["initial_component"]:
                    raise ValueError("Energy or connected component changed")
            flat = [row for row in sample if row["defects"] == 0]
            summaries.append({
                "sweep": window,
                "mean_defect_fraction": sum(row["defects"] for row in sample) / (3 * n * TRIALS),
                "zero_defect_count": len(flat),
                "zero_defect_ever_count": sum(row["first_zero_tick"] >= 0 for row in sample),
                "unfiltered_connected_count": sum(row["root_component"] == n for row in sample),
                "joint_connected_zero_radius_one_count": sum(
                    row["root_component"] == n and row["cubic_radius"] >= 1 for row in flat
                ),
                "joint_connected_zero_radius_two_count": sum(
                    row["root_component"] == n and row["cubic_radius"] >= 2 for row in flat
                ),
                "mean_heat_quanta_per_site": sum(row["heat"] for row in sample) / (n * TRIALS),
            })
        late = [row for row in records if (row["n"], row["slots"], row["sweep"]) == (n, slots, 10000)]
        last = summaries[-1]
        late_occupation = sum(row["late_zero"] / row["late_total"] for row in late) / TRIALS
        cases.append({
            "n": n,
            "slots": slots,
            "initial_defects": [row["initial_defects"] for row in late],
            "trial_summaries": summaries,
            "mean_zero_defect_occupation_after_1000": late_occupation,
            "uninterrupted_zero_defect_count_from_1000": sum(row["uninterrupted_zero"] for row in late),
            "final_zero_defect_radius_histogram": np.bincount(
                [row["cubic_radius"] for row in late if row["defects"] == 0]
            ).tolist(),
            "first_zero_ticks": [row["first_zero_tick"] for row in late],
            "final_defect_counts": [row["defects"] for row in late],
            "mean_accepted_switches": sum(row["accepted_switches"] for row in late) / TRIALS,
            "mean_heat_transfers": sum(row["heat_transfers"] for row in late) / TRIALS,
            "reservoir_bits": n * slots,
            "independent_instruction_entropy_bits_per_history": (
                2 * n * 10000 * tape_entropy_per_tick(n, slots)
            ),
        })
        if slots == 256:
            gates.append({
                "n": n,
                "formation_pass": last["zero_defect_count"] >= 24,
                "late_occupation_pass": late_occupation >= 0.9,
                "local_geometry_pass": last["joint_connected_zero_radius_one_count"] >= 16 if n >= 23 else None,
            })
    return {"case_results": cases, "frozen_gates": gates}


def run(raw_csv=None, diagnostic_csv=None):
    if raw_csv is None:
        with TemporaryDirectory() as temporary:
            engine = Path(temporary) / "formation_engine"
            subprocess.run(
                ["g++", "-std=c++17", "-O3", str(ROOT / "formation_engine.cpp"), "-o", str(engine)],
                check=True,
            )
            subprocess.run([str(engine), "--self-test"], check=True, capture_output=True, text=True)
            raw_csv = subprocess.run([str(engine)], check=True, capture_output=True, text=True).stdout
            diagnostic_csv = subprocess.run(
                [str(engine), "--diagnose"], check=True, capture_output=True, text=True
            ).stdout
    large_primes = (101, 1009, 10007, 100003, 1000003, 100000007)
    return {
        "frozen_protocol_sha256": hashlib.sha256((ROOT / "PROTOCOL.md").read_bytes()).hexdigest(),
        "complete_trial_csv_sha256": hashlib.sha256(raw_csv.encode()).hexdigest(),
        "exact_energy_counts": [exact_energy_counts(n) for n in (3, 4, 5, 6)],
        "exact_connected_zero_geometry": [prime_geometry(n) for n in SIZES],
        "scalable_geometry_bound": [scalable_geometry_bound(n) for n in large_primes],
        "entropy_capacity_bounds": [entropy_bound(n) for n in (*SIZES, *large_primes)],
        "stalled_state_diagnostic": [
            {key: int(value) for key, value in row.items()}
            for row in csv.DictReader(io.StringIO(diagnostic_csv or ""))
        ],
        **analyze_trials(raw_csv),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=Path, help="Analyze an already completed raw replay.")
    parser.add_argument("--diagnostic", type=Path, help="Read an already completed barrier replay.")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(run(
        args.trials.read_text() if args.trials else None,
        args.diagnostic.read_text() if args.diagnostic else None,
    ), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(result, encoding="utf-8")
    else:
        print(result, end="")
