"""All-time clock-position bounds from the exact history-sector labels."""

import argparse
import json
from itertools import product
from pathlib import Path

from integration import FINISH, GATES, HOPS, SITES, apply, expected_final, initial_state
from uniform_integration import CELLS


def inverse_prefix(device, depth):
    for gate in reversed(GATES[:depth]):
        device = apply(device, gate)
    return device


def count_compatible_positions(cells, faults, label):
    start = initial_state(faults, label)
    target = expected_final(faults, label)
    first_prefixes = [inverse_prefix(start, j) for j in range(FINISH + 1)]
    target_prefixes = [inverse_prefix(target, j) for j in range(FINISH + 1)]
    initial_sectors = first_prefixes + [first_prefixes[-1]] * (cells - FINISH - 1)
    target_sectors = set(target_prefixes)
    initial_sector_set = set(initial_sectors)
    early = [j for j, key in enumerate(target_prefixes[:-1]) if key in initial_sector_set]
    eligible = [j for j, key in enumerate(initial_sectors) if key in target_sectors]
    late = initial_sectors.count(target_prefixes[-1])
    upper_bound = min(len(eligible), late + len(early)) / cells
    return {"fault_sites": faults, "label": label, "early_compatible_readouts": early,
            "eligible_initial_clock_positions": eligible,
            "late_compatible_initial_positions": late, "all_time_uniform_mixed_upper_bound": upper_bound}


def run():
    results = {}
    for count in (HOPS + 1, CELLS):
        comparisons = [count_compatible_positions(count, faults, label)
                       for faults in product(range(SITES), repeat=2) for label in (0, 1)]
        max_mixed = max(row["all_time_uniform_mixed_upper_bound"] for row in comparisons)
        max_eligible = max(len(row["eligible_initial_clock_positions"]) for row in comparisons)
        results[str(count)] = {"max_uniform_mixed_success": max_mixed,
                               "max_eligible_positions": max_eligible,
                               "haar_probability_of_ever_reaching_0p99_upper_bound": max_eligible / (count * .99),
                               "all_cases": comparisons}
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
