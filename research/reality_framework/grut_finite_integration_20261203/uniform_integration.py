"""Uniform-coupling extension with an analytic whole-window bound."""

import argparse
import json
from itertools import product
from math import exp, sinh, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from integration import BLANK, FINISH, HOPS, MIN_SUCCESS, SITES, TOLERANCE, expected_final, initial_state, sector


CELLS = 1024
TIMES = np.array([225., 237.5, 250., 262.5, 275.])


def check_program_prefix():
    count = 0
    for faults in product((None, *range(SITES)), repeat=2):
        for label in (0, 1):
            path, _ = sector(initial_state(faults, label), (1.,) * HOPS)
            assert all(frame.pointer == BLANK for frame in path[:FINISH])
            assert all(frame == expected_final(faults, label) for frame in path[FINISH:])
            count += 1
    return count


def whole_window_bound():
    first_bad_norm_squared = FINISH ** 2 / (2 * TIMES[0] ** 2)
    endpoint_correction = TIMES[-1] * exp(-(CELLS - 1) + 2 * TIMES[-1] * sinh(1.))
    success = 1 - (sqrt(first_bad_norm_squared) + endpoint_correction) ** 2
    return success, endpoint_correction


def sine_propagation():
    momenta = np.pi * np.arange(1, CELLS + 1) / (CELLS + 1)
    frequencies = 2 * np.cos(momenta)
    at_head = np.sin(np.arange(1, FINISH + 1)[:, None] * momenta)
    coefficients = (2 / (CELLS + 1)) * at_head * np.sin(momenta)
    phases = np.exp(-1j * TIMES[:, None] * frequencies)
    return phases @ coefficients.T


def sparse_propagation():
    edges = np.ones(CELLS - 1)
    operator = -1j * diags((edges, edges), (-1, 1), shape=(CELLS, CELLS), format="csr")
    initial = np.zeros(CELLS, dtype=complex)
    initial[0] = 1
    # Evaluate from the initial state at each time to avoid the large-start interval path.
    return np.array([expm_multiply(time * operator, initial, traceA=0.) for time in TIMES])


def run():
    prefix_count = check_program_prefix()
    lower_bound, correction = whole_window_bound()
    assert lower_bound >= MIN_SUCCESS
    by_sines = sine_propagation()
    by_exponential = sparse_propagation()
    error = float(np.max(abs(by_sines - by_exponential[:, :FINISH])))
    norm_error = float(np.max(abs(np.sum(abs(by_exponential) ** 2, axis=1) - 1)))
    assert max(error, norm_error) < TOLERANCE
    probabilities = 1 - np.sum(abs(by_sines) ** 2, axis=1)
    assert min(probabilities) >= lower_bound - TOLERANCE
    return {"clock_cells": CELLS, "acting_hops": FINISH, "unit_clock_hop": 1,
            "basis_preparations_checked": prefix_count,
            "window": [float(TIMES[0]), float(TIMES[-1])],
            "certified_joint_lower_bound": float(lower_bound),
            "finite_endpoint_norm_correction": float(correction),
            "max_amplitude_difference": error, "max_norm_squared_error": norm_error,
            "samples": [{"time": float(t), "joint_completion": float(p)}
                        for t, p in zip(TIMES, probabilities, strict=True)]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
