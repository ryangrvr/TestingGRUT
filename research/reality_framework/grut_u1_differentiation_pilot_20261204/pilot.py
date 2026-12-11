"""Exact finite occupation-space trial of growth, service and screening."""

from collections import Counter
from dataclasses import dataclass
from itertools import combinations, permutations, product
import argparse
import hashlib
import json
from math import comb, sqrt
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.sparse import block_diag, coo_matrix
from scipy.sparse.linalg import expm_multiply


TIMES = np.arange(21) / 4
MAIN = (12, 14, 16)
PROBES = {"edge": (1., 0.), "edge_and_relay": (.60, .16)}
TOL = 5e-10
HELD = -1


def graph_masks(n, capacity, edges):
    bond = {pair: 1 << i for i, pair in enumerate(edges)}
    free = [capacity] * n

    def visit(v, mask):
        if v == n:
            yield mask
            return
        neighbors = [u for u in range(v + 1, n) if free[u]]
        for count in range(min(free[v], len(neighbors)) + 1):
            for chosen in combinations(neighbors, count):
                new_mask = mask
                for u in chosen:
                    free[u] -= 1
                    new_mask |= bond[v, u]
                yield from visit(v + 1, new_mask)
                for u in chosen:
                    free[u] += 1

    yield from visit(0, 0)


def occupied(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def neighbors_of(n, edges, mask):
    neighbors = [set() for _ in range(n)]
    for i in occupied(mask):
        u, v = edges[i]
        neighbors[u].add(v)
        neighbors[v].add(u)
    return neighbors


def source_component(neighbors):
    reached, stack = {0}, [0]
    while stack:
        for u in neighbors[stack.pop()] - reached:
            reached.add(u)
            stack.append(u)
    return reached


def relabelings(n, groups, edges):
    bits = {pair: 1 << i for i, pair in enumerate(edges)}
    for block_perms in product(*(permutations(group) for group in groups)):
        forward = list(range(n))
        for group, targets in zip(groups, block_perms, strict=True):
            for u, v in zip(group, targets, strict=True):
                forward[u] = v
        inverse = [0] * n
        for u, v in enumerate(forward):
            inverse[v] = u
        bit_map = tuple(bits[tuple(sorted((forward[u], forward[v])))] for u, v in edges)
        yield tuple(forward), tuple(inverse), bit_map


@dataclass
class Orbit:
    mask: int
    weight: int
    neighbors: list
    component: set
    positions: tuple
    slots: tuple
    counts: tuple
    offset: int


class Basis:
    """Uniform coherent graph and marked-probe orbit vectors."""

    def __init__(self, n, capacity, groups):
        self.n, self.capacity = n, capacity
        self.edges = tuple(combinations(range(n), 2))
        self.orbits, self.image = [], {}
        group = tuple(relabelings(n, groups, self.edges))
        index = 0
        for mask in graph_masks(n, capacity, self.edges):
            if mask in self.image:
                continue
            orbit_index = len(self.orbits)
            stubs = tuple(occupied(mask))
            symmetries = [set() for _ in range(n)]
            weight = 0
            for forward, inverse, bit_map in group:
                target = sum(bit_map[k] for k in stubs)
                if target not in self.image:
                    self.image[target] = (orbit_index, inverse)
                    weight += 1
                if target == mask:
                    for v, u in enumerate(forward):
                        symmetries[v].add(u)
            assert weight > 0
            representatives = tuple(sorted({min(orbit) for orbit in symmetries}))
            positions = (HELD,) + representatives
            slots = tuple(positions.index(min(orbit)) for orbit in symmetries)
            counts = (1,) + tuple(len(symmetries[u]) for u in representatives)
            neighbors = neighbors_of(n, self.edges, mask)
            self.orbits.append(Orbit(mask, weight, neighbors, source_component(neighbors),
                                     positions, slots, counts, index))
            index += len(positions)
        self.graph_weights = np.array([orbit.weight for orbit in self.orbits])
        self.probe_weights = np.array([
            orbit.weight * count for orbit in self.orbits for count in orbit.counts
        ])
        self.held_slots = np.array([orbit.offset for orbit in self.orbits])
        self.n_graph = len(self.orbits)
        self.n_probe = len(self.probe_weights)

    def indices(self, mask, position):
        index, inverse = self.image[mask]
        orbit = self.orbits[index]
        return index, orbit.offset + (0 if position == HELD else orbit.slots[inverse[position]])

    def toggles(self, orbit):
        for i, (u, v) in enumerate(self.edges):
            if (orbit.mask & (1 << i)
                    or max(len(orbit.neighbors[u]), len(orbit.neighbors[v])) < self.capacity):
                yield orbit.mask ^ (1 << i)

    def prepared_graph(self, inside):
        m = self.n // 2
        assert inside == set(range(m))
        edges = {tuple(sorted((off + i, off + ((i + 1) % m))))
                 for off in (0, m) for i in range(m)}
        return sum(1 << i for i, edge in enumerate(self.edges) if edge in edges)


def sparse(rows, cols, data, size):
    result = coo_matrix((data, (rows, cols)), shape=(size, size)).tocsr()
    difference = result - result.T
    if difference.nnz:
        assert np.max(np.abs(difference.data)) < 1e-12
    return result


class Operators:
    def __init__(self, basis):
        self.basis = basis
        g1, g2 = [], []
        p1, p2, pw = [], [], []
        hop = {name: ([], [], []) for name in ("edge", "relay", "screened", "unscreened", "launch")}
        full, rooted_size, rooted_branch, graphs, locations = [], [], [], [], []

        def add(name, start, end, coefficient=1.):
            rows, cols, entries = hop[name]
            rows.append(end)
            cols.append(start)
            entries.append(coefficient * sqrt(basis.probe_weights[start] / basis.probe_weights[end]))

        for g_index, orbit in enumerate(basis.orbits):
            g1.extend(basis.image[mask][0] for mask in basis.toggles(orbit))
            g2.extend([g_index] * (len(g1) - len(g2)))
            full.append(len(orbit.neighbors[0]) == basis.capacity)
            rooted_size.append(len(orbit.component))
            rooted_branch.append(any(len(orbit.neighbors[v]) >= 3 for v in orbit.component))
            for offset, pos in enumerate(orbit.positions):
                start = orbit.offset + offset
                graphs.append(g_index)
                locations.append(pos)
                for mask in basis.toggles(orbit):
                    _, target = basis.indices(mask, pos)
                    p1.append(target)
                    p2.append(start)
                    pw.append(sqrt(basis.probe_weights[start] / basis.probe_weights[target]))
                if pos == HELD or pos == 0:
                    _, target = basis.indices(orbit.mask, 0 if pos == HELD else HELD)
                    add("launch", start, target)
                if pos == HELD:
                    continue
                adjacent = orbit.neighbors[pos]
                for receiver in adjacent:
                    _, target = basis.indices(orbit.mask, receiver)
                    add("edge", start, target)
                paths = Counter(
                    receiver for via in adjacent
                    for receiver in orbit.neighbors[via] if receiver != pos
                )
                for receiver, count in paths.items():
                    _, target = basis.indices(orbit.mask, receiver)
                    add("relay", start, target, count)
                for receiver in set(range(basis.n)) - adjacent - {pos}:
                    _, target = basis.indices(orbit.mask, receiver)
                    add("unscreened", start, target, 1 / (basis.n - 1))
                    if max(len(adjacent), len(orbit.neighbors[receiver])) < basis.capacity:
                        add("screened", start, target, 1 / (basis.n - 1))

        wg = np.sqrt(basis.graph_weights[g2] / basis.graph_weights[g1])
        rate = 1 / sqrt(basis.n - 1)
        self.graph = rate * sparse(g1, g2, wg, basis.n_graph)
        self.graph_probe = rate * sparse(p1, p2, pw, basis.n_probe)
        self.hop = {name: sparse(*entries, basis.n_probe) for name, entries in hop.items()}
        self.full = np.array(full)
        self.graphs = np.array(graphs)
        self.locations = np.array(locations)
        self.rooted_size = np.array(rooted_size)
        self.rooted_branch = np.array(rooted_branch)
        self.same_component = np.array([
            pos in basis.orbits[g].component for g, pos in zip(graphs, locations, strict=True)
        ])

    def hamiltonian(self, probe, arm, vacuum=False, repair=True):
        basis = self.basis
        n = basis.n_graph
        g = self.graph if arm != "graph_cut" else self.graph * 0
        if vacuum:
            late = g
            refill_dest = np.arange(n)
        else:
            j1, j2 = PROBES[probe]
            late = j1 * self.hop["edge"] + j2 * self.hop["relay"] + self.hop["launch"]
            if arm != "graph_cut":
                late = late + self.graph_probe
            if arm in {"screened", "unscreened", "graph_cut"}:
                late = late + self.hop["unscreened" if arm == "unscreened" else "screened"]
            refill_dest = basis.held_slots
        base = block_diag((g, g, g, late), format="csr")
        sites = np.arange(n)
        rows = np.concatenate((sites, 2 * n + self.full.nonzero()[0] if repair else [],
                               2 * n + sites)).astype(int)
        cols = np.concatenate((n + sites, n + self.full.nonzero()[0] if repair else [],
                               3 * n + refill_dest)).astype(int)
        ones = np.ones(rows.size)
        service = sparse(np.r_[rows, cols], np.r_[cols, rows], np.r_[ones, ones], base.shape[0])
        return base + service


def initial(basis, name, dimension, inside):
    state = np.zeros(dimension, dtype=complex)
    if name == "blank":
        state[basis.image[0][0]] = 1.
    elif name == "one_bond":
        for i, orbit in enumerate(basis.orbits):
            if orbit.mask.bit_count() == 1:
                state[i] = sqrt(orbit.weight / comb(basis.n, 2))
    elif name == "two_cycles":
        mask = basis.prepared_graph(inside)
        state[basis.image[mask][0]] = 1.
    else:
        raise ValueError(name)
    assert abs(np.vdot(state, state) - 1) < TOL
    return state


def evolve(h, state):
    generator = -1j * h
    result = expm_multiply(generator, state, start=0., stop=5., num=len(TIMES),
                           traceA=generator.diagonal().sum())
    norm_error = float(np.max(np.abs((abs(result)**2).sum(axis=1) - 1)))
    assert norm_error < TOL
    direct_error = 0.
    for index in MAIN:
        timestep = TIMES[index]
        reference = expm_multiply(timestep * generator, state,
                                  traceA=timestep * generator.diagonal().sum())
        direct_error = max(direct_error, float(np.linalg.norm(reference - result[index])))
    assert direct_error < TOL
    return result, {"max_norm_error": norm_error, "max_absolute_time_state_error": direct_error}


def formation_readout(operator, states):
    basis = operator.basis
    n = basis.n_graph
    g = operator.graphs
    mobile = np.abs(states[:, 3 * n:]) ** 2
    rest = np.abs(states[:, :3 * n].reshape(len(states), 3, n)) ** 2
    g_large = operator.rooted_size >= max(3, (basis.n + 1) // 2)
    sent = operator.locations != HELD
    delivered = operator.same_component & (operator.locations > 0)
    large_and_delivered = g_large[g] & delivered
    scalar = {
        "large_source_component": mobile[:, g_large[g]].sum(axis=1)
                                  + rest[:, :, g_large].sum(axis=(1, 2)),
        "branch_in_source_component": mobile[:, operator.rooted_branch[g]].sum(axis=1)
                                      + rest[:, :, operator.rooted_branch].sum(axis=(1, 2)),
        "damaged": rest[:, 1].sum(axis=1),
        "depleted_and_audited": rest[:, 2].sum(axis=1),
        "recharged_and_audited": mobile.sum(axis=1),
        "sent": mobile[:, sent].sum(axis=1),
        "read_inside_large_component_and_recharged": mobile[:, large_and_delivered].sum(axis=1),
    }
    return time_rows(scalar)


def time_rows(scalar):
    return [
        {"time": float(t), **{name: float(values[i]) for name, values in scalar.items()}}
        for i, t in enumerate(TIMES)
    ]


class ExteriorReceiver:
    """Trace out the source device and all carrier modes in the initial tagged region."""

    def __init__(self, operator, inside):
        basis = self.basis = operator.basis
        self.inside = tuple(sorted(inside))
        self.external = (operator.locations >= 0) & ~np.isin(operator.locations, self.inside)
        self.useful_inside = (operator.locations > 0) & np.isin(operator.locations, self.inside)
        self.stored = operator.locations == HELD
        self.keep_graph = np.array([orbit.component == inside
                                    and all(len(orbit.neighbors[i]) == 2 for i in inside)
                                    for orbit in basis.orbits])
        self.keep_probe = self.keep_graph[operator.graphs]
        self.labelled_graph_ids = np.array([record[0] for record in basis.image.values()])
        self.labelled_probe_ids = [
            np.array([basis.indices(mask, pos)[1] for mask in basis.image])
            for pos in (HELD, *self.inside)
        ]
        self.graph_normalize = 1 / np.sqrt(basis.graph_weights[self.labelled_graph_ids])
        self.probe_normalize = [1 / np.sqrt(basis.probe_weights[i])
                                for i in self.labelled_probe_ids]

    def distance(self, with_probe, without_probe, outer_weight):
        n = self.basis.n_graph
        g = self.labelled_graph_ids
        prim = (with_probe[:3 * n].reshape(3, n)[:, g] * self.graph_normalize).T
        late = [
            with_probe[3 * n + slot] * normal for slot, normal in
            zip(self.labelled_probe_ids, self.probe_normalize, strict=True)
        ]
        vacuum = (without_probe.reshape(4, n)[:, g] * self.graph_normalize).T
        columns = np.column_stack((prim, *late, vacuum))
        gram = columns.conj().T @ columns
        eigenvalues, vectors = np.linalg.eigh(gram)
        assert np.min(eigenvalues) > -TOL
        root = (vectors * np.sqrt(np.maximum(eigenvalues, 0))) @ vectors.conj().T
        signs = np.ones(root.shape[0])
        signs[-vacuum.shape[1]:] = -1.
        reduced = (root * signs) @ root
        assert abs(np.trace(reduced) + outer_weight) < TOL
        value = float((outer_weight + np.abs(np.linalg.eigvalsh(reduced)).sum()) / 2)
        assert outer_weight - TOL <= value <= 1 + TOL
        return value

    def readout(self, active, vacuum):
        n = self.basis.n_graph
        mobile = np.abs(active[:, 3 * n:]) ** 2
        rest = np.abs(active[:, :3 * n].reshape(len(active), 3, n)) ** 2
        outside = mobile[:, self.external].sum(axis=1)
        inside = mobile[:, self.useful_inside].sum(axis=1)
        distance = [self.distance(a, b, x) for a, b, x in zip(active, vacuum, outside, strict=True)]
        scalar = {
            "inner_delivery": inside,
            "exterior_delivery": outside,
            "graphs_and_exterior_distance": np.array(distance),
            "launched": mobile[:, ~self.stored].sum(axis=1),
            "recharged_and_audited": mobile.sum(axis=1),
            "retained_region": mobile[:, self.keep_probe].sum(axis=1)
                               + rest[:, :, self.keep_graph].sum(axis=(1, 2)),
            "retained_region_and_inner_delivery": mobile[:, self.keep_probe & self.useful_inside].sum(axis=1),
        }
        return time_rows(scalar)


def formation(n, c):
    basis = Basis(n, c, ((0,), tuple(range(1, n))))
    operators = Operators(basis)
    runs = {}
    for probe in PROBES:
        for arm in ("screened", "unscreened"):
            h = operators.hamiltonian(probe, arm)
            for prep in ("blank", "one_bond"):
                state = initial(basis, prep, h.shape[0], None)
                trajectory, audit = evolve(h, state)
                runs[f"{probe}/{arm}/{prep}"] = {"samples": formation_readout(operators, trajectory),
                                                "numerical_audit": audit}
        if (n, c) == (6, 2):
            h = operators.hamiltonian(probe, "screened", repair=False)
            trajectory, audit = evolve(h, initial(basis, "blank", h.shape[0], None))
            rows = formation_readout(operators, trajectory)
            assert max(row["recharged_and_audited"] for row in rows) < TOL
            runs[f"{probe}/repair_cut/blank"] = {"samples": rows, "numerical_audit": audit}
    return {"vertices": n, "capacity": c, "labelled_graphs": len(basis.image),
            "graph_orbits": basis.n_graph, "active_dimension": 3*basis.n_graph + basis.n_probe,
            "runs": runs}


def screening(n):
    m = n // 2
    inside = set(range(m))
    basis = Basis(n, 2, ((0,), tuple(range(1, m)), tuple(range(m, n))))
    operators = Operators(basis)
    receiver = ExteriorReceiver(operators, inside)
    runs = {}
    for arm in ("screened", "unscreened", "contact_only", "graph_cut"):
        h = operators.hamiltonian(None, arm, vacuum=True)
        state = initial(basis, "two_cycles", h.shape[0], inside)
        without_probe, vacuum_audit = evolve(h, state)
        for probe in PROBES:
            h = operators.hamiltonian(probe, arm)
            state = initial(basis, "two_cycles", h.shape[0], inside)
            with_probe, audit = evolve(h, state)
            rows = receiver.readout(with_probe, without_probe)
            runs[f"{probe}/{arm}"] = {"samples": rows, "numerical_audit": audit,
                                     "vacuum_audit": vacuum_audit}
            if arm == "graph_cut":
                assert max(row["exterior_delivery"] for row in rows) < TOL
                assert min(row["retained_region"] for row in rows) > 1 - TOL
    return {"vertices": n, "capacity": 2, "labelled_graphs": len(basis.image),
            "graph_orbits": basis.n_graph, "active_dimension": 3*basis.n_graph + basis.n_probe,
            "runs": runs}


def decisions(formations, screenings):
    result = {}
    for c in (2, 3):
        rows = [run["samples"][j] for record in formations if record["capacity"] == c
                and record["vertices"] >= 6 for k, run in record["runs"].items()
                if "/screened/" in k for j in MAIN]
        result[f"capacity_{c}_formation_gate"] = {
            "passed": all(r["large_source_component"] >= .60 and
                          r["read_inside_large_component_and_recharged"] >= .15 for r in rows),
            "minimum_large_source_component": min(r["large_source_component"] for r in rows),
            "minimum_joint_success": min(r["read_inside_large_component_and_recharged"] for r in rows),
            "registered_points": len(rows),
        }
    checks = []
    for record in screenings:
        for probe in PROBES:
            active = record["runs"][f"{probe}/screened"]["samples"]
            control = record["runs"][f"{probe}/unscreened"]["samples"]
            for i in MAIN:
                row, null = active[i], control[i]
                tests = {
                    "inside": row["inner_delivery"] >= .15,
                    "absolute_exterior": row["exterior_delivery"] <= .05,
                    "relative_exterior": row["exterior_delivery"] <= null["exterior_delivery"] / 2,
                    "enlarged_receiver": row["graphs_and_exterior_distance"] <= .10,
                }
                checks.append({"vertices": record["vertices"], "probe": probe, "time": row["time"],
                               "tests": tests})
    result["screening_gate"] = {"passed": all(all(x["tests"].values()) for x in checks), "checks": checks}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--audit-only", action="store_true")
    args = parser.parse_args()
    from verify import labelled_oracle

    audit = labelled_oracle()
    if args.audit_only:
        record = {"labelled_oracle": audit}
    else:
        formations, screenings = [], []
        for n, c in ((4, 2), (6, 2), (8, 2), (6, 3), (7, 3)):
            formations.append(formation(n, c))
            print(f"Formation complete for N={n}, capacity={c}", flush=True)
        for n in (6, 8):
            screenings.append(screening(n))
            print(f"Screening complete for N={n}", flush=True)
        record = {"formations": formations, "screenings": screenings,
                  "decisions": decisions(formations, screenings), "labelled_oracle": audit}
    record["environment"] = {"python": platform.python_version(), "numpy": np.__version__,
                             "scipy": scipy.__version__}
    record["spec_sha256"] = hashlib.sha256(Path(__file__).with_name("TEST_SPEC.md").read_bytes()).hexdigest()
    args.output.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
