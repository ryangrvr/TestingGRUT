"""Stationary phase mismatches and an exact finite edge mode in the return law."""

import argparse
import json
from math import sqrt
from pathlib import Path

import numpy as np

from assembly import TOLERANCE
from coordination import SCHEDULE, delivery_index, diagonal_disorder_evolve, operator, path_weights


def scenarios(radius):
    base = path_weights(radius)
    for name, span in (
        ("formation", slice(0, radius)),
        ("outgoing", slice(2*radius+6, None)),
        ("fault_and_repair", slice(2*radius+2, 2*radius+6)),
    ):
        changed = base.copy()
        changed[span] *= .85
        yield name, changed
    for strength in (.05, .15):
        for first in ("weak", "strong"):
            sign = -1 if first == "weak" else 1
            alternating = base.copy()
            alternating[::2] = 1 + sign*strength
            alternating[1::2] = 1 - sign*strength
            yield f"alternating_{first}_{strength:.2f}", alternating


def zero_mode(weights, target):
    """Compute the exact A-sublattice mode with a weak first bond."""
    ratio = float(weights[0]/weights[1])
    assert 0 < ratio < 1 and len(weights) % 2 == 0
    mode = np.zeros(len(weights)+1)
    mode[::2] = (-ratio)**np.arange(len(weights)//2+1)
    mode /= np.linalg.norm(mode)
    numerical_residual = float(np.linalg.norm(operator(weights) @ mode))
    assert numerical_residual < TOLERANCE
    weight_at_source = float(mode[0]**2)
    weight_at_target = float(np.dot(mode[target:], mode[target:]))
    cap = (sqrt(max(0., 1-weight_at_source)) + sqrt(weight_at_source*weight_at_target))**2
    return {"source_weight": weight_at_source, "mode_delivery_weight": weight_at_target,
            "all_time_delivery_cap": cap, "eigenpair_residual": numerical_residual,
            "limiting_cap": ratio**2}


def run(radius):
    rows = []
    target = delivery_index(radius)
    for name, w in scenarios(radius):
        scores = []
        for c in SCHEDULE:
            psi = diagonal_disorder_evolve(w, np.zeros(len(w)+1), radius*c)
            scores.append(float(np.vdot(psi[target:], psi[target:]).real))
        row = {"R": radius, "case": name, "raw_delivery": scores,
               "three_sample_gate": min(scores) >= .55}
        if name.startswith("alternating_weak"):
            diagnostic = zero_mode(w, target)
            assert max(scores) <= diagnostic["all_time_delivery_cap"] + TOLERANCE
            row.update(diagnostic)
        rows.append(row)
    print(radius, [(r["case"], round(r["raw_delivery"][1], 6)) for r in rows], flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    rows = [row for radius in (128,512,2048,4096) for row in run(radius)]
    args.output.write_text(json.dumps({"t_over_R": SCHEDULE, "rows": rows},
                                      sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    main()
