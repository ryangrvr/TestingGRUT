"""Measure transverse long-wavelength modes before homogenizing the cell."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, null_space

from effective_tensor import ARMS, DIRECTIONS, epsilon_edge, layer, periodic_cell


PERIOD = 8
WAVENUMBERS = (.03, .015, .0075)
STEPS = np.array([[1, 0], [1, 0], [0, 1]])


class BlochCell:
    def __init__(self, arm):
        self.arm = arm
        heights = 4 if arm == "staggered_deletion" else 1
        self.periods = (PERIOD, heights)
        self.vertices = np.arange(PERIOD * heights).reshape(self.periods)
        indices = np.full(self.periods + (3,), -1, dtype=int)
        edges = []
        weights = []
        self.corners = []
        magnetic = []
        for u, z in np.ndindex(self.periods):
            for axis in range(3):
                w = float(epsilon_edge(u, z, axis, PERIOD, arm))
                if w > 0:
                    indices[u, z, axis] = len(edges)
                    target = (np.array([u, z]) + STEPS[axis]) % self.periods
                    edges.append((self.vertices[u, z], self.vertices[*target], axis))
                    weights.append(w)
        for u, z in np.ndindex(self.periods):
            anchor = np.array([u, z])
            for r in range(3):
                s, t = (r + 1) % 3, (r + 2) % 3
                flank_s = (anchor + STEPS[s]) % self.periods
                flank_t = (anchor + STEPS[t]) % self.periods
                face = (
                    indices[u, z, s], indices[*flank_s, t],
                    indices[*flank_t, s], indices[u, z, t],
                )
                if min(face) >= 0:
                    self.corners.append((face, s, t))
                    weight = layer(u + (STEPS[s, 0] + STEPS[t, 0]) / 2, PERIOD)
                    magnetic.append(1 / weight if arm == "matched_laminate" else 1.)
        self.edges = edges
        self.electric = np.array(weights)
        self.magnetic = np.array(magnetic)

    def modes(self, direction, magnitude):
        k = magnitude * direction
        phase = np.exp(1j*k)
        gradient = np.zeros((len(self.edges), self.vertices.size), dtype=complex)
        for e, (origin, target, axis) in enumerate(self.edges):
            gradient[e, origin] -= 1
            gradient[e, target] += phase[axis]
        curl = np.zeros((len(self.corners), len(self.edges)), dtype=complex)
        for p, (edge_cycle, s, t) in enumerate(self.corners):
            np.add.at(curl[p], list(edge_cycle), [1, phase[s], -phase[t], -1])
        chain_error = np.max(np.abs(curl @ gradient))
        assert chain_error < 1e-12
        sqrt_e = np.sqrt(self.electric)
        constraint = (sqrt_e[:, None] * gradient).conj().T
        screen = null_space(constraint, rcond=1e-11)
        operator = np.sqrt(self.magnetic)[:, None] * (curl @ (screen / sqrt_e[:, None]))
        energy = operator.conj().T @ operator
        spectrum = eigh(energy, eigvals_only=True)
        assert min(spectrum) > -1e-10
        positive = spectrum[spectrum > 1e-10]
        return {
            "wave_number_per_link": magnitude,
            "extra_zero_modes": int(len(spectrum) - len(positive)),
            "lowest_two_nongradient_squared_speeds": (np.maximum(spectrum[:2], 0) / magnitude**2).tolist(),
            "lowest_two_positive_squared_speeds": (positive[:2] / magnitude**2).tolist(),
            "max_complex_chain_error": float(chain_error),
        }


def run():
    report = []
    for arm in ARMS:
        static = periodic_cell(PERIOD, arm)
        cell = BlochCell(arm)
        assert [len(cell.edges), len(cell.corners)] == static["edge_and_face_counts_in_reduced_cell"]
        waves = {}
        for direction in ("oblique_normal", "in_plane_tangent", "vertical"):
            prediction = static["wave_probes"][direction]["squared_speed"]
            results = [cell.modes(DIRECTIONS[direction], magnitude) for magnitude in WAVENUMBERS]
            if arm in ("uniform", "matched_laminate", "same_speed_unmatched"):
                expected = np.asarray(prediction)
                observed = results[-1]["lowest_two_nongradient_squared_speeds"]
                assert results[-1]["extra_zero_modes"] == 0
                assert np.max(np.abs(observed / expected - 1)) < .01
            waves[direction] = {"effective_squared_speeds": prediction, "finite_wave_numbers": results}
        report.append({"arm": arm, "waves": waves})
    return {"period": PERIOD, "replays": report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2) + "\n")


if __name__ == "__main__":
    main()
