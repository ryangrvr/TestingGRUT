"""Test reversible stabilization and identify which transitions carry escape."""

from collections import defaultdict
from functools import cache
import argparse
from math import sqrt
import hashlib
import json
from pathlib import Path

import numpy as np

from pilot import (
    Basis, ExteriorReceiver, Operators, PROBES, TOL,
    decisions, evolve, formation_readout, initial, neighbors_of, sparse,
)


SLOW = .25


def changed_graph_operators(basis, arm, inside=None):
    rows_graph, cols_graph, data_graph = [], [], []
    rows_probe, cols_probe, data_probe = [], [], []
    unit = 1 / sqrt(basis.n - 1)
    edges_by_bit = {1 << i: edge for i, edge in enumerate(basis.edges)}
    for g, orbit in enumerate(basis.orbits):
        for target_mask in basis.toggles(orbit):
            bit = orbit.mask ^ target_mask
            u, v = edges_by_bit[bit]
            if arm == "cut_cross_links" and ((u in inside) != (v in inside)):
                continue
            rate = unit
            if arm == "slow_saturated":
                new_bond = int(not (orbit.mask & bit))
                if min(len(orbit.neighbors[u]), len(orbit.neighbors[v])) + new_bond == basis.capacity:
                    rate *= SLOW
            target_g = basis.image[target_mask][0]
            rows_graph.append(target_g)
            cols_graph.append(g)
            data_graph.append(rate * sqrt(basis.graph_weights[g] / basis.graph_weights[target_g]))
            for slot, p in enumerate(orbit.positions):
                origin = orbit.offset + slot
                _, target = basis.indices(target_mask, p)
                rows_probe.append(target)
                cols_probe.append(origin)
                data_probe.append(rate * sqrt(basis.probe_weights[origin] / basis.probe_weights[target]))
    return (sparse(rows_graph, cols_graph, data_graph, basis.n_graph),
            sparse(rows_probe, cols_probe, data_probe, basis.n_probe))


def local_graph_arms(operators, inside=None):
    baseline = operators.graph, operators.graph_probe
    if inside is not None:
        yield "cut_cross_links", changed_graph_operators(operators.basis, "cut_cross_links", inside)
    yield "slow_saturated", changed_graph_operators(operators.basis, "slow_saturated")
    yield "slow_all", tuple(SLOW * h for h in baseline)


def formation(n, c):
    basis = Basis(n, c, ((0,), tuple(range(1, n))))
    operator = Operators(basis)
    arms = {}
    for graph_arm, graphs in local_graph_arms(operator):
        operator.graph, operator.graph_probe = graphs
        runs = {}
        for probe in PROBES:
            h = operator.hamiltonian(probe, "screened")
            for prep in ("blank", "one_bond"):
                trajectory, audit = evolve(h, initial(basis, prep, h.shape[0], None))
                runs[f"{probe}/screened/{prep}"] = {"samples": formation_readout(operator, trajectory),
                                                   "numerical_audit": audit}
        arms[graph_arm] = {"vertices": n, "capacity": c, "runs": runs}
    return arms


def screening(n):
    m = n // 2
    inside = set(range(m))
    basis = Basis(n, 2, ((0,), tuple(range(1, m)), tuple(range(m, n))))
    operator = Operators(basis)
    receiver = ExteriorReceiver(operator, inside)
    arms = {}
    for graph_arm, graphs in local_graph_arms(operator, inside):
        operator.graph, operator.graph_probe = graphs
        h = operator.hamiltonian(None, "screened", vacuum=True)
        vacuum, vacuum_audit = evolve(h, initial(basis, "two_cycles", h.shape[0], inside))
        probes = ("screened", "contact_only" if graph_arm == "cut_cross_links" else "unscreened")
        runs = {}
        for residual in probes:
            for probe in PROBES:
                h = operator.hamiltonian(probe, residual)
                active, audit = evolve(h, initial(basis, "two_cycles", h.shape[0], inside))
                rows = receiver.readout(active, vacuum)
                if graph_arm == "cut_cross_links" and residual == "contact_only":
                    assert max(s["exterior_delivery"] for s in rows) < TOL
                runs[f"{probe}/{residual}"] = {"samples": rows, "numerical_audit": audit,
                                              "vacuum_audit": vacuum_audit}
        arms[graph_arm] = {"vertices": n, "capacity": 2, "runs": runs}
    return arms


def exterior_taylor(n):
    bonds = tuple((u, v) for u in range(n) for v in range(u+1, n))
    m = n // 2
    initial_edges = {tuple(sorted((off + i, off + (i+1) % m)))
                     for off in (0, m) for i in range(m)}
    initial_mask = sum(1 << j for j, edge in enumerate(bonds) if edge in initial_edges)
    rate, weak = 1 / sqrt(n - 1), 1 / (n - 1)

    @cache
    def graph_terms(mask):
        adj = neighbors_of(n, bonds, mask)
        toggles = [mask ^ (1 << i) for i, (u, v) in enumerate(bonds)
                   if mask & (1 << i) or max(len(adj[u]), len(adj[v])) < 2]
        return adj, toggles

    answers = {}
    for arm, first, expected in (
        ("unscreened", 1, m * weak**2),
        ("screened", 3, 16 * m * rate**4 * weak**2),
        ("contact_only", 4, 16 * m * rate**6),
    ):
        amplitudes = {(initial_mask, 0): 1.}
        weights = []
        for order in range(1, first + 1):
            nxt = defaultdict(float)
            for (mask, pos), amplitude in amplitudes.items():
                adj, toggles = graph_terms(mask)
                for target in toggles:
                    nxt[target, pos] += rate * amplitude
                for q in set(range(n)) - {pos}:
                    if q in adj[pos]:
                        nxt[mask, q] += amplitude
                    elif arm == "unscreened" or (arm == "screened" and max(len(adj[pos]), len(adj[q])) < 2):
                        nxt[mask, q] += weak * amplitude
            weights.append(sum(value**2 for (_, q), value in nxt.items() if q >= m))
            amplitudes = nxt
        assert all(x == 0 for x in weights[:-1])
        assert abs(weights[-1] - expected) < TOL
        answers[arm] = {"first_exterior_amplitude_order": first,
                        "computed_squared_H_power_norm": weights[-1],
                        "analytic_squared_H_power_norm": expected}
    return answers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    formations, screenings = defaultdict(list), defaultdict(list)
    for n, c in ((6, 2), (8, 2), (6, 3), (7, 3)):
        for label, record in formation(n, c).items():
            formations[label].append(record)
        print(f"Follow-up formation complete for N={n}, capacity={c}", flush=True)
    for n in (6, 8):
        for label, record in screening(n).items():
            screenings[label].append(record)
        print(f"Follow-up screening complete for N={n}", flush=True)
    verdicts = {k: decisions(formations[k], screenings[k]) for k in ("slow_saturated", "slow_all")}
    data = {"formations": formations, "screenings": screenings, "decisions": verdicts,
            "taylor_support": {n: exterior_taylor(n) for n in (6, 8, 12)}}
    data["spec_sha256"] = hashlib.sha256(Path(__file__).with_name("FOLLOWUP_SPEC.md").read_bytes()).hexdigest()
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
