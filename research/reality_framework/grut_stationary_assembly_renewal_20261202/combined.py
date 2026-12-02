"""Stationary joint assembly, carrier motion, two repairs and a finite pointer."""

from math import ceil, pi, sqrt
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.sparse import diags, identity, kron

from assembly import coordinates, evolve, generator, TOLERANCE
from renewal import ladder


RADIUS_SAMPLES = (16, 32, 64, 128)
PROBE_COUPLINGS = {"A": (.25, 0.), "B": (.20, .05)}
PACKETS = 2
REPAIR_GRADES = 2 * PACKETS + 1


def common_operator(radius, probe, rate):
    length, depth = coordinates(radius)
    graph = generator(radius, probe)
    cap_present = (length > 0).astype(float)
    repair = ladder(PACKETS)
    raw = (kron(graph, identity(REPAIR_GRADES), format="csr")
           + rate * kron(diags(cap_present, format="csr"), repair, format="csr"))
    keep = np.r_[0, np.arange(REPAIR_GRADES, raw.shape[0])]
    active = raw[keep, :][:, keep].tocsr()
    stages = np.tile(np.arange(REPAIR_GRADES), len(length))
    length = np.repeat(length, REPAIR_GRADES)[keep]
    depth = np.repeat(depth, REPAIR_GRADES)[keep]
    return active, length, depth, stages[keep]


def readout(plus, minus, mask):
    first, second = plus[mask], minus[mask]
    pos = np.vdot(first, first).real
    neg = np.vdot(second, second).real
    overlap = np.vdot(second, first)
    half_difference = (pos - neg) / 2
    raw_contrast = sqrt(half_difference**2 + overlap.imag**2)
    weight = (pos + neg) / 2
    assert raw_contrast <= weight + TOLERANCE
    return {"probability": float(weight), "weighted_pointer_contrast": raw_contrast,
            "conditional_pointer_contrast": raw_contrast / weight if weight else 0.}


def test(radius, label, probe, rate, eta):
    h, length, depth, stage = common_operator(radius, probe, rate)
    cap_projection = diags((length > 0).astype(float), format="csr")
    time = pi*radius/2
    plus = evolve(h + eta * cap_projection, 0, time)
    minus = evolve(h - eta * cap_projection, 0, time)
    formed = length >= ceil(3*radius/4)
    paid = stage == 4
    arrived = depth >= ceil(radius/10)
    joint = readout(plus, minus, formed & paid & arrived)
    total = readout(plus, minus, length >= 0)
    probabilities = (np.abs(plus)**2 + np.abs(minus)**2) / 2
    assert abs(total["probability"] - 1.) < TOLERANCE
    return {
        "probe": label, "repair_rate": rate, "pointer_rate": eta, "R": radius, "time": time,
        "Hilbert_dimension_per_pointer_branch": len(length),
        "three_event_joint": joint,
        "formation_probability": float(probabilities[formed].sum()),
        "two_repairs_probability": float(probabilities[paid].sum()),
        "arrival_probability": float(probabilities[arrived].sum()),
        "pointer_contrast_unconditioned": total["weighted_pointer_contrast"],
        "irreversible_stage_assumed": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records = []
    for radius in RADIUS_SAMPLES:
        for which, (rate, eta) in {"size_matched": (2/radius, .5/radius),
                                   "fixed_rates": (1., .25)}.items():
            for name, hops in PROBE_COUPLINGS.items():
                record = test(radius, name, hops, rate, eta)
                record["rate_family"] = which
                records.append(record)
                print(f"R={radius}, {which}, {name}: {record['three_event_joint']['probability']:.5f}",
                      flush=True)
    targets = {
        which: all(row["three_event_joint"]["probability"] >= .1 for row in records
                   if row["rate_family"] == which)
        for which in ("size_matched", "fixed_rates")
    }
    args.output.write_text(json.dumps({"records": records, "scaling_targets": targets},
                                      indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
