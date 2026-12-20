"""Stationary exchanges, probes, and outcome projectors for the frozen trial."""

from collections import Counter
from math import sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from colored_graph import AWAY, EMPTY, HELD, RESERVED, RETURN
from pilot import neighbors_of, source_component


PROBES = {"edge": (1., 0.), "edge_and_relay": (.60, .16)}
ARMS = ("singleton_witness", "unrestricted", "witness_cut")
TIMES = np.arange(17) / 2
REGISTERED = (6, 7, 8)
LATER = (10, 11, 12)


class Entries:
    def __init__(self):
        self.rows, self.cols, self.values = [], [], []

    def add(self, row, col, value):
        self.rows.append(row)
        self.cols.append(col)
        self.values.append(value)

    def matrix(self, size):
        return sparse.coo_matrix((self.values, (self.rows, self.cols)), shape=(size, size)).tocsr()


def graph_moves(basis, mask, code, adjacent, written, fixed):
    capacity = basis.capacity
    for edge, (i, j) in enumerate(basis.edges):
        shift = 2 * edge
        state = (code >> shift) & 3
        occupied = state != EMPTY
        if state == RESERVED or (not occupied and len(adjacent[i]) < capacity and len(adjacent[j]) < capacity):
            if edge not in fixed:
                admissible = len(adjacent[i]) == occupied or len(adjacent[j]) == occupied
                wedge = len(written[i] & written[j])
                target_mask, target_code = mask ^ (1 << edge), code ^ (RESERVED << shift)
                yield ("singleton" if admissible else "other"), 1., target_mask, target_code
                if wedge:
                    yield "witness", wedge, target_mask, target_code
        if state in (RESERVED, RETURN):
            yield "write", 1., mask, code ^ ((RESERVED ^ RETURN) << shift)
        if state in (RETURN, AWAY):
            yield "transport", 1., mask, code ^ ((RETURN ^ AWAY) << shift)


def probe_moves(basis, at, adjacent, written):
    for p in written[at]:
        yield "edge", p, 1.
    for p, count in Counter(p for w in written[at] for p in written[w] if p != at).items():
        yield "relay", p, count
    if len(adjacent[at]) < basis.capacity:
        for p in range(basis.n):
            if p != at and p not in adjacent[at] and len(adjacent[p]) < basis.capacity:
                yield "weak", p, 1.


def absmax(matrix):
    return float(np.max(np.abs(matrix.data), initial=0.))


class Operators:
    def __init__(self, basis, exterior=(), fixed=()):
        self.basis = basis
        n, gsize, psize = basis.n, basis.n_graph, basis.n_probe
        leading = ("singleton", "other", "witness", "write", "transport")
        graph_entries = {name: Entries() for name in leading}
        probe_entries = {name: Entries() for name in (*leading, "edge", "relay", "weak")}
        self.repairable = np.zeros(gsize, dtype=bool)
        self.large = np.zeros(gsize, dtype=bool)
        self.large_delivery = np.zeros(psize, dtype=bool)
        self.outside = np.isin(basis.probe_positions, exterior)
        self.inside = (basis.probe_positions > 0) & ~self.outside
        self.intact = np.zeros(gsize, dtype=bool)
        self.cross = np.zeros(gsize, dtype=bool)
        self.written_cross = np.zeros(gsize, dtype=bool)
        self.joined = np.zeros(gsize, dtype=bool)
        self.joined_cores = np.zeros(gsize, dtype=bool)
        exterior_set = set(exterior)
        source_tags = set(range(n)) - exterior_set
        core_pairs = ((0, 1), (3, 4))
        fixed_edges = {basis.edge_index[p] for p in fixed}

        for i, graph in enumerate(basis.graphs):
            topology = basis.topologies[graph.topology]
            mask, code = topology.mask, graph.code
            adjacent = neighbors_of(n, basis.edges, mask)
            written_mask = sum(1 << e for e in topology.edges if ((code >> (2 * e)) & 3) >= RETURN)
            written = neighbors_of(n, basis.edges, written_mask)
            component = source_component(written)
            self.repairable[i] = len(written[0]) == basis.capacity
            self.large[i] = len(component) >= max(3, (n + 1) // 2)
            self.joined[i] = len(source_component(adjacent)) == n
            if exterior_set:
                self.intact[i] = all(source_tags - {v} <= written[v] for v in source_tags)
                self.cross[i] = any(adjacent[v] & exterior_set for v in source_tags)
                self.written_cross[i] = any(written[v] & exterior_set for v in source_tags)
                self.joined_cores[i] = self.joined[i] and all(b in adjacent[a] for a, b in core_pairs)
            for local, at in enumerate(graph.positions):
                p = graph.offset + local
                self.large_delivery[p] = self.large[i] and at > 0 and at in component
                if at == HELD:
                    continue
                for name, end, amplitude in probe_moves(basis, at, adjacent, written):
                    q = graph.offset + graph.slots[end]
                    probe_entries[name].add(q, p, amplitude * sqrt(basis.probe_weights[p] / basis.probe_weights[q]))

            for name, amplitude, target_mask, target_code in graph_moves(
                    basis, mask, code, adjacent, written, fixed_edges):
                target, map_base, map_code = basis.lookup(target_mask, target_code)
                graph_entries[name].add(target, i, amplitude * sqrt(graph.weight / basis.graph_weights[target]))
                for local, at in enumerate(graph.positions):
                    p = graph.offset + local
                    q = basis.local_index(target, at, map_base, map_code)
                    probe_entries[name].add(q, p, amplitude * sqrt(basis.probe_weights[p] / basis.probe_weights[q]))
        self.graph_parts = {name: entries.matrix(gsize) for name, entries in graph_entries.items()}
        self.probe_parts = {name: entries.matrix(psize) for name, entries in probe_entries.items()}
        self.hermiticity_error = max(absmax(m - m.T) for m in (*self.graph_parts.values(), *self.probe_parts.values()))
        assert self.hermiticity_error < 1.e-12

    def hamiltonian(self, arm, probe, *, weak=True, transport=True, repair=True, vacuum=False):
        basis = self.basis
        n, gsize = basis.n, basis.n_graph
        direct = 1. / sqrt(n - 1)
        weights = {"singleton": direct, "other": direct if arm == "unrestricted" else 0.,
                   "witness": 0. if arm == "witness_cut" else .5, "write": 1., "transport": float(transport)}
        g = sum(w * self.graph_parts[k] for k, w in weights.items() if w)
        if vacuum:
            advanced = g
        else:
            j1, j2 = PROBES[probe]
            probe_weights = weights | {"edge": j1, "relay": j2, "weak": float(weak) / (n - 1)}
            advanced = sum(w * self.probe_parts[k] for k, w in probe_weights.items() if w)
        graph = sparse.block_diag((g, g, g, advanced), format="csr")
        s = np.arange(gsize, dtype=int)
        service = Entries()

        def exchange(left, right):
            for a, b in zip(left, right, strict=True):
                service.add(a, b, 1.)
                service.add(b, a, 1.)

        exchange(s, gsize + s)
        if repair:
            allowed = s[self.repairable]
            exchange(gsize + allowed, 2 * gsize + allowed)
        hold = s if vacuum else basis.hold
        exchange(2 * gsize + s, 3 * gsize + hold)
        if not vacuum:
            launch = np.fromiter((x.offset + x.slots[0] for x in basis.graphs), dtype=int)
            exchange(3 * gsize + hold, 3 * gsize + launch)
        result = graph + service.matrix(graph.shape[0])
        assert absmax(result - result.T) < 1.e-12
        return result

    def initial(self, start, *, vacuum=False, launched=False):
        b = self.basis
        if start == "blank":
            graph = np.zeros(b.n_graph)
            graph[b.lookup(0, 0)[0]] = 1.
        elif start == "one_reservation":
            graph = np.array([
                sqrt(g.weight / len(b.edges)) if g.code.bit_count() == 1 and
                len(b.topologies[g.topology].edges) == 1 and
                g.code == RESERVED << (2 * b.topologies[g.topology].edges[0]) else 0.
                for g in b.graphs])
        else:
            phase = {"triangles_return": RETURN, "triangles_away": AWAY}[start]
            mask, code = b.encode((u, v, phase) for u, v in b.edges if (u < 3) == (v < 3))
            graph = np.zeros(b.n_graph)
            graph[b.lookup(mask, code)[0]] = 1.
        assert abs(np.linalg.norm(graph) - 1.) < 1.e-13
        psi = np.zeros(4 * b.n_graph if vacuum else b.size)
        if launched:
            assert not vacuum
            root_slots = np.array([g.offset + g.slots[0] for g in b.graphs])
            psi[3 * b.n_graph + root_slots] = graph
        else:
            psi[:b.n_graph] = graph
        return psi

    def scores(self, states):
        b, g = self.basis, self.basis.n_graph
        p = np.square(np.abs(states))
        advanced = p[:, 3 * g:]
        total = p[:, :g] + p[:, g:2 * g] + p[:, 2 * g:3 * g] + np.add.reduceat(advanced, b.hold, axis=1)
        inside_intact = self.inside & self.intact[b.graph_index_for_probe]
        return {
            "large_written_component": total[:, self.large].sum(axis=1),
            "large_and_audited_delivery": advanced[:, self.large_delivery].sum(axis=1),
            "audited_recharged": advanced.sum(axis=1),
            "inner_delivery": advanced[:, self.inside].sum(axis=1),
            "original_triangle_written": total[:, self.intact].sum(axis=1),
            "inner_delivery_and_intact": advanced[:, inside_intact].sum(axis=1),
            "exterior_delivery": advanced[:, self.outside].sum(axis=1),
            "occupied_cross": total[:, self.cross].sum(axis=1),
            "written_cross": total[:, self.written_cross].sum(axis=1),
            "joined_occupied": total[:, self.joined].sum(axis=1),
            "joined_with_both_core_bonds": total[:, self.joined_cores].sum(axis=1),
        }


def evolve(h, start, *, absolute=()):
    generator = -1j * h
    trace = complex(generator.diagonal().sum())
    states = expm_multiply(generator, start, start=TIMES[0], stop=TIMES[-1], num=len(TIMES), traceA=trace)
    error = max((np.linalg.norm(states[i] - expm_multiply(TIMES[i] * generator, start,
                                                         traceA=TIMES[i] * trace)) for i in absolute), default=0.)
    norm_error = float(np.max(np.abs(np.sum(np.abs(states) ** 2, axis=1) - 1.)))
    assert max(error, norm_error) < 5.e-9, (error, norm_error)
    return states, {"absolute_time_vector_error": float(error), "norm_error": norm_error}
