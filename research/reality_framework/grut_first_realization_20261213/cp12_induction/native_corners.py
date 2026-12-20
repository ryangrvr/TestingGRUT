"""Pinned CP-12 virtual electric corner and magnetic hinge coefficients."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "native_marker"))
from native_marker import load_cp12


FIGURE_EIGHT = [[0, 1, 2, 3], [0, 4, 5, 6]]
HINGE = [[0, 1, 2, 3], [1, 0, 4, 5]]
SQUARE, HEXAGON = HINGE[0], [0, 4, 5, 1, 2, 3]
MASSES = (4, 8)
MOTIFS = ((0, 0), (1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2), (2, 2))


def edges_in(cycles):
    edges = set()
    for cycle in cycles:
        edges.update(tuple(sorted(pair)) for pair in zip(cycle, cycle[1:] + cycle[:1]))
    return sorted(edges)


@dataclass
class Cell:
    model: object
    n: int
    edges: list

    def __post_init__(self):
        numbered = list(itertools.combinations(range(self.n), 2))
        self.ids = {e: k for k, e in enumerate(numbered)}
        self.mask = sum(1 << self.ids[e] for e in self.edges)
        self.vmask = (1 << self.n) - 1
        bits = ((1 << len(numbered)) - 1) << self.n
        self.neutral = bits, (0,) * (2 * len(numbered))
        self.legs = []
        for i, j in self.edges:
            e = self.ids[i, j]
            self.legs.extend([(i, e, 2 * e, 1), (j, e, 2 * e + 1, -1)])
        self.check(self.neutral)

    def check(self, state):
        bits, flux = state
        assert not np.any(self.model.gauss(self.n, (self.mask, bits, flux)))

    def dressed(self, cycles, fluxes):
        bits, electric = self.neutral
        electric = list(electric)
        for cycle, strength in zip(cycles, fluxes):
            for i, j in zip(cycle, cycle[1:] + cycle[:1]):
                e = self.ids[tuple(sorted((i, j)))]
                leg = 2 * e + int(i > j)
                electric[leg] += strength
                electric[2 * e + 1 - int(i > j)] -= strength
        state = bits, tuple(electric)
        self.check(state)
        return state

    def hops(self, state):
        bits, electric = state
        for vertex, edge, leg, sign in self.legs:
            middle = self.n + edge
            for target, origin, shift in ((vertex, middle, 1), (middle, vertex, -1)):
                move = self.model.hop(bits, target, origin)
                if move is not None:
                    next_bits, fermion_sign = move
                    displaced = list(electric)
                    displaced[leg] += shift
                    yield (next_bits, tuple(displaced)), sign * fermion_sign

    def action(self, packet, excited_only=False):
        out = defaultdict(F)
        for state, coef in packet.items():
            for target, sign in self.hops(state):
                if not excited_only or target[0] & self.vmask:
                    out[target] += coef * sign
        return {state: value for state, value in out.items() if value}

    def resolvent(self, packet, start, mass, electric):
        base = sum(v**2 for v in start[1])
        output = {}
        for (bits, flux), value in packet.items():
            number = (bits & self.vmask).bit_count()
            assert number > 0
            gap = 2 * mass * number + electric * F(sum(v**2 for v in flux) - base, 2)
            assert gap > 0
            output[bits, flux] = -value / gap
        return output

    def direct_electric(self, state, mass, electric):
        first = self.action({state: F(1)}, True)
        dressed = self.resolvent(first, state, mass, electric)
        second = self.action(dressed, True)
        again = self.resolvent(second, state, mass, electric)
        e2 = sum(first[k] * value for k, value in dressed.items())
        e4 = sum(second[k] * value for k, value in again.items()) - e2 * sum(v * v for v in dressed.values())
        return e2, e4

    def conflict_electric(self, state, mass, electric):
        """Exact fourth-order local formula, and its quadratic electric part."""
        delta = 2 * mass + electric / 2
        fluxes = [state[1][leg] for _, _, leg, _ in self.legs]
        gaps = [delta + electric * ell for ell in fluxes]
        e2 = -sum(1 / g for g in gaps)
        e4 = sum(1 / g**3 for g in gaps)
        quadratic = sum(6 * n**2 for n in fluxes)
        for i, j in itertools.combinations(range(len(gaps)), 2):
            vi, ei, _, _ = self.legs[i]
            vj, ej, _, _ = self.legs[j]
            if vi == vj or ei == ej:
                x, y = gaps[i], gaps[j]
                e4 += (x + y) / (x**2 * y**2)
                a, b = fluxes[i], fluxes[j]
                quadratic += 4 * (a*a + b*b + a*b)
        degrees = np.bincount([v for v, _, _, _ in self.legs], minlength=self.n)
        direct_diagonal = 4 * sum(
            (int(degrees[i] + degrees[j]) + 1) * state[1][2*self.ids[i, j]]**2
            for i, j in self.edges
        )
        assert quadratic == direct_diagonal
        return e2, e4, electric**2 / delta**5 * quadratic

    def cycle_amplitude(self, cycle, mass, electric):
        """Minimum-order resolvent coefficient at the neutral vacuum energy."""
        events = []
        for i, j in zip(cycle, cycle[1:] + cycle[:1]):
            e = self.n + self.ids[tuple(sorted((i, j)))]
            sign = 1 if i < j else -1
            events += [(i, e, sign), (e, j, -sign)]
        term_count = len(events)
        slots = 1 << term_count
        weights = [F(0) for _ in range(slots)]
        bits_at = [None] * slots
        initial_bits, _ = self.neutral
        weights[0] = 1
        bits_at[0] = initial_bits
        for subset in range(slots - 1):
            if not weights[subset]:
                continue
            bits = bits_at[subset]
            for k, (target, origin, orient) in enumerate(events):
                if subset & (1 << k):
                    continue
                step = self.model.hop(bits, target, origin)
                if step is None:
                    continue
                new_bits, sign = step
                finish = subset | (1 << k)
                if bits_at[finish] is not None:
                    assert bits_at[finish] == new_bits
                bits_at[finish] = new_bits
                denominator = 1
                if finish < slots - 1:
                    number = (new_bits & self.vmask).bit_count()
                    assert number > 0
                    denominator = -(2 * mass * number + electric * F(finish.bit_count(), 2))
                weights[finish] += F(weights[subset]) * sign * orient / denominator
        assert bits_at[-1] == initial_bits and weights[-1] > 0
        return weights[-1], sum(b is not None for b in bits_at)


def static_coefficient(length, mass):
    coefficient = F(1)
    for k in range(length):
        coefficient *= (F(1, 2) - k) / (k + 1)
    return length * abs(coefficient) / mass**(2 * length - 1)


def electric_case(cell, cycles, mass, electric):
    results = {}
    fourth = {}
    for x, y in MOTIFS:
        initial = cell.dressed(cycles, (x, y))
        direct = cell.direct_electric(initial, mass, electric)
        leading, next_order, quadratic = cell.conflict_electric(initial, mass, electric)
        assert direct == (leading, next_order)
        key = f"{x},{y}"
        results[key] = {
            "H2_diagonal": float(leading), "H4_diagonal": float(next_order),
            "H4_quadratic_from_edge_diagonal": float(quadratic),
        }
        fourth[x, y] = next_order
    joint = fourth[1, 1] - fourth[1, 0] - fourth[0, 1] + fourth[0, 0]
    mixed = fourth[2, 2] - fourth[2, 1] - fourth[1, 2] + fourth[1, 1]
    return {
        "sectors": results,
        "connected_H4_11": float(joint),
        "H4_11_minus_1_minus1": float(fourth[1, 1] - fourth[1, -1]),
        "finite_background_mixed_H4_difference": float(mixed),
        "exact_direct_resolver_agreement": True,
    }


def static_fourier(hinge, mass):
    n = 24
    p, q = 2 * np.pi * np.indices((n, n)) / n
    matrix = np.zeros(p.shape + (hinge.n, len(hinge.edges)), dtype=complex)
    for k, (i, j) in enumerate(hinge.edges):
        if (i, j) == (2, 3):
            phase = p
        elif (i, j) == (4, 5):
            phase = q
        else:
            phase = 0.
        matrix[..., i, k] = np.exp(1j * phase)
        matrix[..., j, k] = -1
    gram = matrix @ np.swapaxes(matrix.conj(), -2, -1)
    eig = np.maximum(np.linalg.eigvalsh(gram), 0)
    energy = -np.sum(eig / (mass + np.sqrt(mass**2 + eig)), axis=-1)
    controls = {}
    for m, n in ((1, 0), (0, 1), (1, 1), (1, -1)):
        measured = np.mean(energy * np.exp(-1j * (m*p + n*q)))
        assert abs(measured.imag) < 5e-14
        controls[f"{m},{n}"] = float(measured.real)
    return controls


def run(model):
    assert model.HOP == 1 and model.ELECTRIC == .25
    g = F(1, 4)
    figure = Cell(model, 7, edges_in(FIGURE_EIGHT))
    hinge = Cell(model, 6, edges_in(HINGE))
    runs = []
    for m in MASSES:
        j4, j6 = static_coefficient(4, m), static_coefficient(6, m)
        measured4, count4 = hinge.cycle_amplitude(SQUARE, m, F(0))
        measured6, count6 = hinge.cycle_amplitude(HEXAGON, m, F(0))
        assert measured4 == j4 and measured6 == j6
        elect4, _ = hinge.cycle_amplitude(SQUARE, m, g)
        elect6, _ = hinge.cycle_amplitude(HEXAGON, m, g)
        be = electric_case(figure, FIGURE_EIGHT, m, g)
        small = 24 * g**4 / (2*m+g/2)**7
        be["leading_11_quartic_coefficient"] = float(small)
        runs.append({
            "mass": m, "electric_figure_eight": be,
            "electric_hinge": electric_case(hinge, HINGE, m, g),
            "magnetic": {
                "square_J4_static": float(j4), "hinge_J6_static": float(j6),
                "static_J6_over_J4": float(j6/j4),
                "square_vacuum_resolvent": float(elect4), "hinge_vacuum_resolvent": float(elect6),
                "vacuum_resolvent_J6_over_J4": float(elect6/elect4),
                "reachable_leg_subsets_including_endpoints": [count4, count6],
                "epsilon_zero_exact_frozen_angle_fourier": static_fourier(hinge, m),
            },
        })
    return {"runs": runs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cp12-model", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(load_cp12(args.cp12_model)), indent=2) + "\n")


if __name__ == "__main__":
    main()
