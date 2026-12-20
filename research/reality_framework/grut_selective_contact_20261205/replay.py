#!/usr/bin/env python3
"""Replay fixed selective-contact comparisons and export the decision record."""

import argparse
from dataclasses import asdict
import hashlib
import json
import os
from pathlib import Path
import platform
import time

for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
          "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
import scipy

from model import ASSISTED_WINDOW, Apparatus, Law, PROFILES, TIMES, WINDOW, evolve
from receivers import VIEWS, Input, Receiver, identity_scores


ROOT = Path(__file__).resolve().parent
COLD_SLOW = Law(native_rate=.01, native_clasp_conduction=0.)
ASSISTED = ("stars_work_assisted", "stars_work_assisted_cut", "blank_work_assisted")
CASES = {
    "mature_selective": ("mature", (True, True), Law()),
    "mature_conducting": ("mature", (True, True), Law(contact_lane=1.)),
    "mature_no_ordinary_cross": ("mature", (True, True), Law(bare_lane=0., contact_lane=0.)),
    "mature_encounter_cut": ("mature", (True, True), Law(encounter=False)),
    "mature_contact_cut": ("mature", (True, True), Law(contact=False)),
    "mature_bank_cut": ("mature", (True, True), Law(parking=False)),
    "mature_repair_cut": ("mature", (True, True), Law(repair=False)),
    "stars_selective": ("stars", (True, True), Law()),
    "blank_selective": ("blank", (False, False), Law()),
    "mature_cold": ("mature", (True, True), Law(native_clasp_conduction=0.)),
    "mature_slow": ("mature", (True, True), Law(native_rate=.01)),
    "mature_cold_slow": ("mature", (True, True), COLD_SLOW),
    "mature_cold_slow_lanes_cut": ("mature", (True, True), Law(native_rate=.01, native_clasp_conduction=0.,
                                                              bare_lane=0., contact_lane=0.)),
    "mature_cold_slow_contact_cut": ("mature", (True, True), Law(native_rate=.01, native_clasp_conduction=0.,
                                                                contact=False)),
    "stars_cold_slow": ("stars", (True, True), COLD_SLOW),
    "blank_cold_slow": ("blank", (False, False), COLD_SLOW),
    "stars_work_assisted": ("stars", (True, True), COLD_SLOW),
    "stars_work_assisted_cut": ("stars", (True, True), Law(native_rate=.01, native_clasp_conduction=0.,
                                                          work_write=False)),
    "blank_work_assisted": ("blank", (False, False), COLD_SLOW),
}


def write(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


def metadata(seconds, window=WINDOW):
    return {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
            "spec_sha256": hashlib.sha256((ROOT / "TEST_SPEC.md").read_bytes()).hexdigest(),
            "followup_sha256": hashlib.sha256((ROOT / "FOLLOWUP_SPEC.md").read_bytes()).hexdigest(),
            "assisted_sha256": hashlib.sha256((ROOT / "ASSISTED_SPEC.md").read_bytes()).hexdigest(),
            "wall_seconds": seconds, "times": TIMES.tolist(), "window_indices": list(window)}


def receiver_runs(app, active, vacuum, scores, window):
    fixed = Input((0, 0), (True, True))
    idle = Input()
    ordinary_rx = Receiver(app, fixed, fixed, right_vacuum=True)
    dark_rx = Receiver(app, idle, idle, right_vacuum=True)
    unauthorized_rxs = {
        "no_consent": Receiver(app, Input((0, 0)), Input((1, 0))),
        "remote_withholds": Receiver(app, Input((0, 0), (True, False)), Input((1, 0), (True, False))),
        "origin_withholds": Receiver(app, Input((0, 0), (False, True)), Input((1, 0), (False, True))),
    }
    intended_rxs = {
        str(b): Receiver(app, Input((0, b), (True, True)), Input((1, b), (True, True))) for b in (0, 1)
    }
    # The mode index already distinguishes the whole work position. Changing its
    # constant permit or flipping both encodings of the remote input's bit only
    # renames tensor coordinates. Withheld permits give identical preparations.
    assert ordinary_rx.same_coordinates(dark_rx)
    assert intended_rxs["0"].same_coordinates(intended_rxs["1"])
    assert all(r.preparations_coincide() for r in unauthorized_rxs.values())
    unused = {name: dict.fromkeys(VIEWS, 0.) for name in unauthorized_rxs}
    receivers = {}
    for i in window:
        ordinary = ordinary_rx.distances(active[i], vacuum[i])
        assert scores["ordinary_exterior_carrier"][i] <= ordinary["exterior"] + 5.e-10
        intended = intended_rxs["0"].distances(active[i], active[i])
        assert abs(intended["exterior"] - scores["remote_work"][i]) < 5.e-10
        receivers[str(TIMES[i])] = {"ordinary_present_vs_vacuum": ordinary, "ordinary_idle": ordinary,
                                    "intended_fixed_remote_bit": {"0": intended, "1": intended}, "unauthorized": unused}
    return receivers


def run_case(name):
    t0 = time.perf_counter()
    start, arms, law = CASES[name]
    assisted = name in ASSISTED
    window = ASSISTED_WINDOW if assisted else WINDOW
    audit_times = tuple(sorted(set(window) | set(WINDOW))) if assisted else WINDOW
    app = Apparatus(arms=arms, assisted=assisted)
    vac = app.hamiltonian(law, "edge", vacuum=True)
    empty, vacuum_error = evolve(vac, app.initial(start, vacuum=True), absolute=window)
    cases = {}
    for probe in PROFILES:
        h = app.hamiltonian(law, probe)
        states, errors = evolve(h, app.initial(start), absolute=window)
        scores = app.scores(states)
        if not law.contact or not law.encounter or not all(app.arms) or (assisted and not law.work_write):
            assert not np.any(scores["joined"])
        if name == "mature_repair_cut":
            assert not np.any(scores["audited_recharged"])
        assert np.max(scores["joined"] + scores["intact_source_triangle"]) <= 1. + 5.e-10
        assert np.max(abs(scores["joined_both_core_bonds"] - scores["joined"])) < 5.e-10
        views = receiver_runs(app, states, empty, scores, audit_times)
        result = {"scores": {k: v.tolist() for k, v in scores.items()}, "receivers": views,
                  "identity": identity_scores(scores),
                  "identity_phase_fault": identity_scores(scores, phase_fault=True),
                  "active_dimension": h.shape[0], "active_error": errors}
        task = {}
        for a, b in ((0, 0), (0, 1), (1, 0), (1, 1)):
            physical = Input((a, b), (True, True))
            assert all(physical.work(s, app.origin) == a ^ b for s in range(6, 6 + app.bank))
            task[f"{a}{b}"] = {
                "expected_parity": a ^ b,
                "correct_parity_bank": scores["archive_both_parity_ready"].tolist(),
                "correct_parity_wrong_output": np.zeros_like(TIMES).tolist(),
                "correct_parity_and_audited_inner_reader": scores["joint_audited_inner_reader_and_parity_ready"].tolist(),
            }
        result["permitted_task"] = task
        cases[probe] = result
        print(name, probe, round(time.perf_counter() - t0, 2), flush=True)
    return metadata(time.perf_counter() - t0, window) | {
        "name": name, "start": start, "arms": list(arms), "law": asdict(law), "work_bank_per_module": app.bank,
        "ordinary_reader_per_module": app.readers, "assisted": assisted, "vacuum_dimension": vac.shape[0],
        "vacuum_error": vacuum_error, "profiles": cases,
    }


def decision(record):
    profiles = list(record["profiles"].values())
    window = record["window_indices"]
    points = [p["receivers"][str(TIMES[i])] for p in profiles for i in window]

    def bound_score(name, limit):
        return limit(p["scores"][name][i] for p in profiles for i in window)

    def ordinary_max(view):
        return max(p["ordinary_present_vs_vacuum"][view] for p in points)

    out = {
        "joined_and_archived_min": bound_score("archive_both_parity_ready", min),
        "joint_inner_service_and_permitted_task_min": min(
            d["correct_parity_and_audited_inner_reader"][i]
            for p in profiles for d in p["permitted_task"].values() for i in window),
        "intended_exterior_contrast_min": min(v["exterior"] for p in points for v in p["intended_fixed_remote_bit"].values()),
        "identity_pass": all(p["identity"]["conditional_first_fidelity_when_both_archived"] == 1. and
                             p["identity"]["conditional_second_fidelity_when_both_archived"] == 1. and
                             p["identity_phase_fault"]["conditional_first_fidelity_when_both_archived"] == 0.
                             for p in profiles),
        "ordinary_exterior_carrier_max": bound_score("ordinary_exterior_carrier", max),
        "ordinary_exterior_trace_max": ordinary_max("exterior"),
        "ordinary_all_pairs_trace_max": ordinary_max("all_pairs"),
        "ordinary_all_pairs_and_work_trace_max": ordinary_max("all_pairs_and_work"),
        "unauthorized_contrast_max": max(v["all_pairs_and_work"] for p in points for v in p["unauthorized"].values()),
        "inner_reader_min": bound_score("inner_reader_delivery", min),
        "intact_triangle_min": bound_score("intact_source_triangle", min),
        "largest_join_and_archive_on_grid": max(max(p["scores"]["archive_both_parity_ready"]) for p in profiles),
    }
    out["pass"] = (
        out["joined_and_archived_min"] >= .8 and out["joint_inner_service_and_permitted_task_min"] >= .15
        and out["intended_exterior_contrast_min"] >= .5 and out["identity_pass"]
        and out["ordinary_exterior_carrier_max"] <= .05 and out["ordinary_exterior_trace_max"] <= .1
        and out["ordinary_all_pairs_trace_max"] <= .1 and out["unauthorized_contrast_max"] <= .01)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assay", choices=("all", "audit", "gate", *CASES))
    parser.add_argument("--output", default=ROOT / "data", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.assay in CASES:
        write(args.output / f"{args.assay}.json", run_case(args.assay))
    if args.assay == "all":
        for name in CASES:
            write(args.output / f"{name}.json", run_case(name))
    if args.assay in ("audit", "all"):
        from audit import run_audit
        t0 = time.perf_counter()
        audit = run_audit()
        write(args.output / "audit.json", metadata(time.perf_counter() - t0) | audit)
    if args.assay in ("gate", "all"):
        summaries = {name: decision(json.loads((args.output / f"{name}.json").read_text())) for name in CASES}
        write(args.output / "gate.json", summaries)
        print(json.dumps(summaries, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
