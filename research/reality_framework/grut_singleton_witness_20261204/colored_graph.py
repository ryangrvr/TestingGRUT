"""Exact graph and graph-carrier orbit bases for marked occupation graphs."""

from dataclasses import dataclass
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np


PRIOR = Path(__file__).resolve().parent.parent / "grut_u1_differentiation_pilot_20261204"
sys.path.insert(0, str(PRIOR))
from pilot import graph_masks, occupied, relabelings


EMPTY, RESERVED, RETURN, AWAY = range(4)
HELD = -1


def transform_code(code, edges, shifts):
    return sum(((code >> (2 * edge)) & 3) << shifts[edge] for edge in edges)


@dataclass(slots=True)
class Permutation:
    forward: tuple
    inverse: tuple
    bits: tuple
    shifts: tuple
    inverse_shifts: tuple


def permutations_for(n, groups, edges):
    for vertices, inverse, bits in relabelings(n, groups, edges):
        shifted = tuple((bit.bit_length() - 1) * 2 for bit in bits)
        backwards = [0] * len(bits)
        for edge, location in enumerate(shifted):
            backwards[location // 2] = 2 * edge
        yield Permutation(vertices, inverse, bits, shifted, tuple(backwards))


@dataclass(slots=True)
class Topology:
    mask: int
    edges: tuple
    orbits: dict
    weight: int


@dataclass(slots=True)
class GraphOrbit:
    topology: int
    code: int
    weight: int
    positions: tuple
    counts: tuple
    slots: tuple
    offset: int


class Basis:
    """Normalize coherent orbit vectors for the chosen physically distinct labels."""

    def __init__(self, n, capacity, groups, *, invariant_masks=None):
        assert tuple(sorted(v for group in groups for v in group)) == tuple(range(n))
        self.n, self.capacity = n, capacity
        self.edges = tuple(combinations(range(n), 2))
        self.edge_index = {e: j for j, e in enumerate(self.edges)}
        self.topologies, self.graphs, self.images = [], [], {}
        symmetries = tuple(permutations_for(n, groups, self.edges))
        cursor = 0
        masks = graph_masks(n, capacity, self.edges) if invariant_masks is None else sorted(invariant_masks)
        for mask in masks:
            if mask in self.images:
                continue
            position = len(self.topologies)
            edges = tuple(occupied(mask))
            topology_size = 0
            automorphisms = []
            for p in symmetries:
                image = sum(p.bits[j] for j in edges)
                if image not in self.images:
                    self.images[image] = (position, p)
                    topology_size += 1
                if image == mask:
                    automorphisms.append(p)
            table = {}
            for stages in product((RESERVED, RETURN, AWAY), repeat=len(edges)):
                code = sum(j << (2 * edge) for edge, j in zip(edges, stages, strict=True))
                if code in table:
                    continue
                g = len(self.graphs)
                vertex_orbits = [set() for _ in range(n)]
                coloring_size = 0
                for p in automorphisms:
                    target = transform_code(code, edges, p.shifts)
                    if target not in table:
                        table[target] = (g, p.inverse)
                        coloring_size += 1
                    if target == code:
                        for i, j in enumerate(p.forward):
                            vertex_orbits[i].add(j)
                representatives = tuple(sorted({min(orbit) for orbit in vertex_orbits}))
                positions = (HELD, *representatives)
                slots = tuple(positions.index(min(orbit)) for orbit in vertex_orbits)
                counts = (1, *(len(vertex_orbits[u]) for u in representatives))
                self.graphs.append(GraphOrbit(position, code, topology_size * coloring_size,
                                              positions, counts, slots, cursor))
                cursor += len(positions)
            assert len(table) == 3 ** len(edges)
            self.topologies.append(Topology(mask, edges, table, topology_size))
        self.graph_weights = np.array([g.weight for g in self.graphs], dtype=np.int64)
        self.probe_weights = np.array([g.weight * v for g in self.graphs for v in g.counts], dtype=np.int64)
        self.hold = np.array([g.offset for g in self.graphs], dtype=np.int64)
        self.graph_index_for_probe = np.repeat(np.arange(len(self.graphs)), [len(g.positions) for g in self.graphs])
        self.probe_positions = np.array([p for g in self.graphs for p in g.positions], dtype=np.int64)
        self.n_graph, self.n_probe = len(self.graphs), len(self.probe_weights)
        self.size = 3 * self.n_graph + self.n_probe
        assert self.graph_weights.sum() * (n + 1) == self.probe_weights.sum()
        if invariant_masks is not None:
            assert set(self.images) == set(invariant_masks)

    def lookup(self, mask, code):
        base_idx, p = self.images[mask]
        representative_code = transform_code(code, occupied(mask), p.inverse_shifts)
        result, color_inverse = self.topologies[base_idx].orbits[representative_code]
        return result, p.inverse, color_inverse

    def local_index(self, g, at, map_base, map_color):
        graph = self.graphs[g]
        return graph.offset if at == HELD else graph.offset + graph.slots[map_color[map_base[at]]]

    def encode(self, links):
        mask, code = 0, 0
        for a, b, phase in links:
            index = self.edge_index[tuple(sorted((a, b)))]
            mask |= 1 << index
            code |= phase << (2 * index)
        return mask, code

    def labelled_states(self):
        """Enumerate labelled graph configurations and their hashed basis indices."""
        for mask, (base_idx, p) in self.images.items():
            top = self.topologies[base_idx]
            for code, (g, inv) in top.orbits.items():
                mask_code = transform_code(code, top.edges, p.shifts)
                local = tuple(self.local_index(g, q, p.inverse, inv) for q in (HELD, *range(self.n)))
                yield mask, mask_code, g, local
