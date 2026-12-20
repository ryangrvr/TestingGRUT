"""Replay the reversible contact writer and its matched record controls."""

import argparse
import hashlib
import json
from math import exp, sinh, sqrt
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import jv


TOLERANCE = 5e-11


def sine_state(size, time):
    sites = np.arange(1, size + 1)
    angles = np.pi * sites / (size + 1)
    basis = sqrt(2 / (size + 1)) * np.sin(sites[:, None] * angles)
    return basis @ (basis[0, :] * np.exp(-2j * time * np.cos(angles)))


def half_line_state(size, time):
    sites = np.arange(size)
    return (-1j) ** sites * (jv(sites, 2 * time) + jv(sites + 2, 2 * time))


def probabilities(state):
    return {
        "vacant": float(abs(state[0]) ** 2),
        "provisional": float(abs(state[1]) ** 2),
        "written": float(np.sum(abs(state[2:]) ** 2)),
        "written_with_entry_empty": float(np.sum(abs(state[3:]) ** 2)),
    }


def single_contact(record_modes):
    size = record_modes + 2
    stop = record_modes / 4
    tail_correction = stop * exp(-(record_modes + 1) + 2 * stop * sinh(1))
    lower = 1 - (3 / (sqrt(2) * 12) + tail_correction) ** 2
    assert lower >= .95
    timings = (0, 1, 2, 4, 8, 12, (12 + stop) / 2, stop)
    seed = np.zeros(size)
    seed[0] = 1
    active_bonds = np.ones(size - 1)
    coupled = diags((active_bonds, active_bonds), (-1, 1), format="csr")
    active_bonds[2:] = 0
    entry_only = diags((active_bonds, active_bonds), (-1, 1), format="csr")
    rows = []
    for time in timings:
        state = sine_state(size, time)
        independent = expm_multiply(-1j * time * coupled, seed, traceA=0.)
        undeveloped = expm_multiply(-1j * time * entry_only, seed, traceA=0.)
        assert abs(np.vdot(state, state) - 1) < TOLERANCE
        oracle_error = float(np.linalg.norm(state - independent))
        assert oracle_error < TOLERANCE
        distance = float(np.linalg.norm(state - half_line_state(size, time)))
        end_at_time = time * exp(-(record_modes + 1) + 2 * time * sinh(1))
        assert distance <= end_at_time + TOLERANCE
        active, inactive = probabilities(state), probabilities(undeveloped)
        assert inactive["written_with_entry_empty"] == 0
        assert abs(inactive["written"] - ((1 - np.cos(sqrt(2) * time)) / 2) ** 2) < TOLERANCE
        if time >= 12:
            assert active["written_with_entry_empty"] >= lower - TOLERANCE
        rows.append({
            "time": time, "propagating_record": active, "entry_only": inactive,
            "sparse_state_error": oracle_error, "half_line_state_error": distance,
        })
    return {"record_modes": record_modes, "window": [12, stop],
            "end_correction_upper": tail_correction, "continuous_away_lower": lower,
            "samples": rows}


def equivalent_contacts(candidate_count, record_modes):
    per_candidate = record_modes + 1
    dimension = 1 + candidate_count * per_candidate
    offsets = [1 + i * per_candidate for i in range(candidate_count)]
    left, right, values = [], [], []
    for offset in offsets:
        links = [(0, offset, 1 / sqrt(candidate_count))]
        links += [(i, i+1, 1.) for i in range(offset, offset+per_candidate-1)]
        for a, b, rate in links:
            left.extend((a, b))
            right.extend((b, a))
            values.extend((rate, rate))
    h = coo_matrix((values, (left, right)), shape=(dimension, dimension)).tocsr()
    seed = np.zeros(dimension)
    seed[0] = 1
    assert abs(np.linalg.norm(h @ seed) - 1) < TOLERANCE
    rows = []
    for time in (12, 14, 16):
        state = expm_multiply(-1j * time * h, seed, traceA=0.)
        assert abs(np.vdot(state, state) - 1) < TOLERANCE
        scored = [float(np.sum(abs(state[offset+2:offset+per_candidate]) ** 2))
                  for offset in offsets]
        total = sum(scored)
        reference = probabilities(sine_state(record_modes+2, time))["written_with_entry_empty"]
        assert max(abs(v - reference / candidate_count) for v in scored) < TOLERANCE
        assert abs(total - reference) < TOLERANCE
        rows.append({"time": time, "away_total": total,
                     "away_by_candidate": scored, "single_contact": reference})
    return {"candidates": candidate_count, "record_modes_per_contact": record_modes, "samples": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    spec = Path(__file__).with_name("CONTACT_TEST_SPEC.md")
    result = {
        "single_contact": [single_contact(modes) for modes in (64, 128, 256)],
        "equivalent_contacts": [equivalent_contacts(number, 64) for number in (2, 8)],
        "signature": {"python": platform.python_version(), "numpy": np.__version__,
                      "scipy": scipy.__version__, "spec_sha256": hashlib.sha256(spec.read_bytes()).hexdigest()},
    }
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    main()
