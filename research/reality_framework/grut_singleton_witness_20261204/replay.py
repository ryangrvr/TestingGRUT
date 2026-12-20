#!/usr/bin/env python3
"""Reproduce the frozen comparisons and record trajectories as JSON."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import time

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import scipy

from colored_graph import Basis
from dynamics import ARMS, LATER, PROBES, REGISTERED, TIMES, Operators, evolve
from receiver import Receiver


SOURCE = Path(__file__).resolve().parent
EXTERIOR = (3, 4, 5)
COUNTERS = (
    ("away_guarded_screened", "triangles_away", "singleton_witness", True, True),
    ("away_unrestricted_screened", "triangles_away", "unrestricted", True, True),
    ("away_witness_cut_screened", "triangles_away", "witness_cut", True, True),
    ("away_guarded_contact_only", "triangles_away", "singleton_witness", False, True),
    ("away_unrestricted_contact_only", "triangles_away", "unrestricted", False, True),
    ("return_guarded_screened", "triangles_return", "singleton_witness", True, True),
    ("return_guarded_transport_cut", "triangles_return", "singleton_witness", True, False),
)


def metadata(label, seconds):
    return {"comparison": label, "python": platform.python_version(), "numpy": np.__version__,
            "scipy": scipy.__version__, "threads_per_blas": 1, "runtime_seconds": seconds,
            "spec_sha256": hashlib.sha256((SOURCE / "TEST_SPEC.md").read_bytes()).hexdigest(),
            "times": TIMES.tolist(), "registered_indices": list(REGISTERED), "later_indices": list(LATER)}


def basis_info(ops):
    b = ops.basis
    return {"n": b.n, "capacity": b.capacity, "labelled_graphs": int(b.graph_weights.sum()),
            "graph_orbits": b.n_graph, "probe_orbits": b.n_probe, "active_dimension": b.size,
            "max_part_hermiticity_error": ops.hermiticity_error}


def formation(n, capacity):
    t0 = time.perf_counter()
    ops = Operators(Basis(n, capacity, ((0,), tuple(range(1, n)))))
    trajectories = {}
    for arm in ARMS:
        for probe in PROBES:
            h = ops.hamiltonian(arm, probe)
            for start in ("blank", "one_reservation"):
                states, errors = evolve(h, ops.initial(start), absolute=(8, 12) if start == "blank" else ())
                scores = ops.scores(states)
                trajectories[f"{arm}/{probe}/{start}"] = {
                    k: scores[k].tolist() for k in ("large_written_component", "large_and_audited_delivery",
                                                    "audited_recharged")
                } | errors
            if n == 6 and arm == "singleton_witness":
                cut = ops.hamiltonian(arm, probe, repair=False)
                states, errors = evolve(cut, ops.initial("blank"))
                scores = ops.scores(states)
                assert max(scores["large_and_audited_delivery"]) == max(scores["audited_recharged"]) == 0.
                trajectories[f"{arm}/{probe}/blank_repair_cut"] = {
                    k: scores[k].tolist() for k in ("large_written_component", "large_and_audited_delivery",
                                                    "audited_recharged")
                } | errors
            print("formation", n, capacity, arm, probe, round(time.perf_counter() - t0, 2), flush=True)
    return metadata("formation", time.perf_counter() - t0) | basis_info(ops) | {"trajectories": trajectories}


def prepared():
    t0 = time.perf_counter()
    ops = Operators(Basis(6, 2, ((0,), (1, 2), EXTERIOR)), exterior=EXTERIOR)
    receiver = Receiver(ops.basis, EXTERIOR)
    trajectories = {}
    for name, start, arm, weak, transport in COUNTERS:
        options = {"weak": weak, "transport": transport}
        vac_h = ops.hamiltonian(arm, "edge", vacuum=True, **options)
        vacuum, vac_errors = evolve(vac_h, ops.initial(start, vacuum=True), absolute=(8,))
        for probe in PROBES:
            h = ops.hamiltonian(arm, probe, **options)
            states, errors = evolve(h, ops.initial(start), absolute=(8,))
            scores = ops.scores(states)
            distances = {str(TIMES[i]): receiver.distances(states[i], vacuum[i], scores["exterior_delivery"][i])
                         for i in REGISTERED}
            trajectories[f"{name}/{probe}"] = {
                "scope": {"arm": arm, "weak": weak, "transport": transport, "start": start},
                "scores": {k: v.tolist() for k, v in scores.items()},
                "receiver": distances, "active_errors": errors, "vacuum_errors": vac_errors,
            }
            print("prepared", name, probe, round(time.perf_counter() - t0, 2), flush=True)
    return metadata("prepared", time.perf_counter() - t0) | basis_info(ops) | {"trajectories": trajectories}


def evaluate_gate(result_dir):
    formation_runs = {}
    for n, c in ((4, 2), (6, 2), (7, 2), (5, 3)):
        with (result_dir / f"formation_N{n}_c{c}.json").open() as infile:
            formation_runs[n, c] = json.load(infile)["trajectories"]
    formation_gate = {}
    for arm in ARMS:
        for window, indices in (("registered", REGISTERED), ("later", LATER)):
            primary = [v for (n, c), trajectories in formation_runs.items() if n in (6, 7) and c == 2
                       for k, v in trajectories.items() if k.startswith(arm + "/") and not k.endswith("repair_cut")]
            minimum_form = min(v["large_written_component"][i] for v in primary for i in indices)
            minimum_joint = min(v["large_and_audited_delivery"][i] for v in primary for i in indices)
            formation_gate[f"{arm}/{window}"] = {
                "minimum_formation": minimum_form, "minimum_joint": minimum_joint,
                "pass": minimum_form >= .60 and minimum_joint >= .15,
            }
    with (result_dir / "prepared.json").open() as infile:
        stress = json.load(infile)["trajectories"]
    stress_gate = {}
    for regime in ("screened", "contact_only"):
        active = [stress[f"away_guarded_{regime}/{probe}"] for probe in PROBES]
        comparator = [stress[f"away_unrestricted_{regime}/{probe}"] for probe in PROBES]
        inner_min = min(x["scores"]["inner_delivery"][i] for x in active for i in REGISTERED)
        intact_min = min(x["scores"]["original_triangle_written"][i] for x in active for i in REGISTERED)
        exterior_max = max(x["scores"]["exterior_delivery"][i] for x in active for i in REGISTERED)
        suppression = all(x["scores"]["exterior_delivery"][i] <=
                          .5 * y["scores"]["exterior_delivery"][i]
                          for x, y in zip(active, comparator, strict=True) for i in REGISTERED)
        receiver_max = max(v["exterior_only"] for x in active for v in x["receiver"].values())
        stress_gate[regime] = {
            "minimum_inner_delivery": inner_min, "minimum_intact_region": intact_min,
            "maximum_exterior_delivery": exterior_max, "at_most_half_of_unrestricted_at_each_sample": suppression,
            "maximum_exterior_only_trace_distance": receiver_max,
            "pass": inner_min >= .15 and intact_min >= .5 and exterior_max <= .05 and suppression and receiver_max <= .10,
        }
    return {"formation": formation_gate, "prepared": stress_gate}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assay", choices=("formation", "prepared", "audit", "gate", "all"))
    parser.add_argument("--output", type=Path, default=SOURCE / "data")
    parser.add_argument("--n", type=int, choices=(4, 5, 6, 7))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    def save(name, result):
        with (args.output / name).open("w") as outfile:
            json.dump(result, outfile, indent=2, sort_keys=True, allow_nan=False)
            outfile.write("\n")

    if args.assay in ("formation", "all"):
        for n, c in ((4, 2), (5, 3), (6, 2), (7, 2)):
            if args.n is None or n == args.n:
                save(f"formation_N{n}_c{c}.json", formation(n, c))
    if args.assay in ("prepared", "all"):
        save("prepared.json", prepared())
    if args.assay in ("audit", "all"):
        from verify import audit
        t0 = time.perf_counter()
        save("audit.json", audit() | metadata("labelled and support audit", time.perf_counter() - t0))
    if args.assay in ("gate", "all"):
        summary = evaluate_gate(args.output)
        save("gate.json", summary)
        print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
