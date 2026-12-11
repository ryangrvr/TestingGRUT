"""Independent finite-shot illustration for the pinned mediator feasibility estimate."""

import argparse
import json
from math import ceil, log, sin, sqrt
from pathlib import Path


def phase_budget(visibility, confidence, phase_error):
    coherences = 3
    settings = 2 * coherences
    quadrature_error = visibility * sin(phase_error / coherences) / sqrt(2.)
    shots = ceil(2 * log(2 * settings / (1 - confidence)) / quadrature_error**2)
    return {"visibility_floor": visibility, "simultaneous_confidence": confidence,
            "phase_error_radians": phase_error, "settings": settings,
            "quadrature_mean_tolerance": quadrature_error, "shots_per_setting": shots,
            "shots_per_trajectory": settings * shots}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = phase_budget(visibility=.90, confidence=.99, phase_error=.030)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
