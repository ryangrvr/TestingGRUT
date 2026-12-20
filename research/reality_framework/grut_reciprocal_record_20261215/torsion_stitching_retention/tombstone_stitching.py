"""Compare local vacancy stitching with independently identified bond clusters."""

import argparse
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.stats import binom

PREVIOUS = Path(__file__).resolve().parents[1] / "native_banks_and_axes"
sys.path.insert(0, str(PREVIOUS))
from endogenous_rank import ClockLaw


SIDES = (16, 32, 64)
POLICIES = {"accept_any_of_eight": (8, 1), "five_of_eighteen": (18, 5)}
LOCAL_COLUMNS = (
    "records", "duplicate_signed_addresses", "maximum_audited_radius", "patch_count",
    "largest_distinct_rank_three_patch", "total_rank_three_records", "largest_other_rank_patch",
    "duplicates_in_largest_rank_three_patch", "rank_three_full_stars",
    "square_stitches", "cube_stitches", "mirrored_tombstones", "conflicting_targets",
    "tombstones", "charged_qualifications", "rank_changes", "uncalibrated_requests",
)


def calibrations():
    earlier = json.loads((PREVIOUS / "endogenous_rank_results.json").read_text())
    cases = json.loads((PREVIOUS / "discrete_sphere_results.json").read_text())["cases"]
    rates, bounds = [], {}
    for rank in range(1, 7):
        alphabet = "corners" if rank <= 2 else "radius2"
        rate = next(c["fast_pass_estimate"] for c in earlier["calibrated_seam_rates"]
                    if c["rank"] == rank and c["alphabet"] == alphabet)
        rates.append(rate)
        if 2 <= rank <= 4:
            case = next(c for c in cases if c["rank"] == rank and c["alphabet"] == alphabet
                        and c["frame_protocol"] == "transport")
            bounds[rank] = case["pass_windows"][0]["with_summable_finite_clock_allowance"]
    return rates, bounds


def mathematics(rates, bounds):
    arms = {}
    for label, (bills, required) in POLICIES.items():
        arms[label] = {
            "paid_qualifications_per_edge": bills, "successes_required": required,
            "rank_rates": [
                {"rank": k,
                 "estimated_open_bond_probability": float(binom.sf(required - 1, bills, rates[k - 1])),
                 "archived_interval_transformed": binom.sf(required - 1, bills, bounds[k]).tolist()}
                for k in (2, 3, 4)
            ],
        }
    no_retry, corroborated = arms.values()
    assert no_retry["rank_rates"][2]["archived_interval_transformed"][0] < .5
    assert no_retry["rank_rates"][2]["estimated_open_bond_probability"] > .5
    assert corroborated["rank_rates"][0]["archived_interval_transformed"][1] < 1/3
    assert corroborated["rank_rates"][1]["archived_interval_transformed"][0] > .5
    assert corroborated["rank_rates"][2]["archived_interval_transformed"][1] < 1/7
    return arms


def call(program, mode, rank, side, bills, required, paths, route_length, rates):
    seed = 18953 + side * 719 + rank * 5393
    args = [str(program), mode, rank, side, bills, required, paths, route_length, seed, *rates]
    process = subprocess.run([str(a) for a in args], capture_output=True, text=True, check=True)
    return np.loadtxt(io.StringIO(process.stdout), dtype=np.int64, ndmin=2)


def aggregate_local(data, side, rank, mode, route):
    median = {label: float(np.median(data[:, col])) for col, label in enumerate(LOCAL_COLUMNS)}
    return {
        "side_sets_record_cap_only": side, "mode": mode, "seed_rank": rank,
        "longest_stitch_witness": route, "paths": len(data), "median": median,
        "paths_with_aliases": int(np.count_nonzero(data[:, 1])),
        "paths_with_a_rank_three_patch": int(np.count_nonzero(data[:, 4])),
        "paths_with_64_distinct_rank_three_addresses_and_full_star":
            int(np.count_nonzero((data[:, 4] >= 64) & (data[:, 8] > 0))),
        "paths_at_record_cap": int(np.count_nonzero(data[:, 0] == side**3)),
        "maximum_distinct_addresses_in_rank_three_patch": int(data[:, 4].max()),
        "maximum_other_rank_patch": int(data[:, 6].max()),
        "maximum_audited_radius": int(data[:, 2].max()),
        "number_of_cube_stitches": int(data[:, 10].sum()),
        "maximum_alias_fraction": float(np.max(data[:, 1] / data[:, 0])),
    }


def run(program, fast):
    rates, bounds = calibrations()
    math = mathematics(rates, bounds)
    fixture = subprocess.run([str(program), "fixtures"], capture_output=True, text=True, check=True)
    fixture_values = [int(f) for f in fixture.stdout.split()]
    charts, local, density_controls = [], [], []
    with tempfile.TemporaryDirectory() as work:
        pending = ClockLaw(Path(work))
        for side in (SIDES[:1] if fast else SIDES):
            # Long-range probability for the oracle and feasibility of the
            # local protocol are scored in different columns.
            histories = 4 if fast else 24
            for rank in (2, 3, 4):
                for name, (bills, votes) in POLICIES.items():
                    results = call(program,"oracle",rank,side,bills,votes,histories,5,rates)
                    charts.append({"side":side,"rank":rank,"policy":name,"paths":histories,
                        "reached_a_box_face":int(results[:, 1].sum()),
                        "median_discovered_when_stopped":float(np.median(results[:, 0])),
                        "median_paid_qualifications":float(np.median(results[:, 2])),
                        "record_budget_stop_without_box_face":
                            int(np.count_nonzero((results[:, 0] >= side**3) & (results[:, 1] == 0)))})
                bills, votes = POLICIES["five_of_eighteen"]
                for route in ((3,5) if rank == 3 else (5,)):
                    results = call(program,"local",rank,side,bills,votes,histories,route,rates)
                    local.append(aggregate_local(results,side,rank,"fixed_local_rank",route))
            for seed in (1,4):
                bills, votes = POLICIES["five_of_eighteen"]
                while True:
                    results = call(program,"germs",seed,side,bills,votes,histories,5,rates)
                    if not results[:, -1].any():
                        break
                    rates.append(pending.call(len(rates) + 1, "radius2"))
                local.append(aggregate_local(results,side,seed,"rank_can_change",5))
            for probability in (.97,1.):
                control = rates.copy()
                control[2] = probability
                results = call(program,"local",3,side,1,1,4 if fast else 12,5,control)
                row = aggregate_local(results,side,3,"prescribed_high_bond_probability",5)
                row["open_port_probability"] = probability
                density_controls.append(row)
    return {
        "fast_smoke_only": fast,
        "one_attempt_rates_by_local_rank": rates,
        "full_statistical_allowance_one_attempt": bounds,
        "hybrid_direction_policy": "corner rays at ranks one and two, radius-two rays above rank two",
        "bond_ballots": math,
        "graph_fixtures": dict(zip(("records_past_tombstone", "mirrored_tombstones",
                                     "six_edge_stitches", "aliases_after_seven_edge_detour"), fixture_values)),
        "supplied_identity_box_reference": charts,
        "local_port_graphs": local,
        "high_density_local_controls": density_controls,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--program", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--fast", action="store_true", help="run only a four-history smoke replay")
    args = p.parse_args()
    output = run(args.program.resolve(), args.fast)
    args.output.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
