"""Trace over the fixed original interior in the labelled occupation basis."""

import numpy as np
from scipy import sparse


def trace_distance(delta):
    return float(np.sum(np.abs(np.linalg.eigvalsh(delta))) / 2.)


def signed_low_rank_distance(columns, signs):
    gram = columns.conj().T @ columns
    eig, vectors = np.linalg.eigh(gram)
    assert eig.min() > -1.e-11
    root = (vectors * np.sqrt(np.maximum(eig, 0.))) @ vectors.conj().T
    return trace_distance((root * signs) @ root)


class Receiver:
    def __init__(self, basis, exterior):
        self.basis = basis
        self.exterior = tuple(exterior)
        self.interior = tuple(v for v in range(basis.n) if v not in exterior)
        count = int(basis.graph_weights.sum())
        codes, self.graphs = np.empty(count, dtype=np.int64), np.empty(count, dtype=np.int64)
        self.local = np.empty((count, basis.n + 1), dtype=np.int64)
        for i, (_, code, g, local) in enumerate(basis.labelled_states()):
            codes[i], self.graphs[i], self.local[i] = code, g, local
        self.g_norm = np.sqrt(basis.graph_weights[self.graphs])
        self.p_norm = np.sqrt(basis.probe_weights[self.local])
        assert np.array_equal(np.bincount(self.graphs), basis.graph_weights)
        assert np.array_equal(np.bincount(self.local.ravel()), basis.probe_weights)
        retained = sum(3 << (2 * j) for j, (u, v) in enumerate(basis.edges) if u in exterior and v in exterior)
        outside_codes, self.visible = np.unique(codes & retained, return_inverse=True)
        inside_codes, self.hidden = np.unique(codes & ~retained, return_inverse=True)
        self.visible_modes, self.hidden_modes = len(exterior) + 1, 4 + len(self.interior) + 1
        self.shape = (len(outside_codes) * self.visible_modes, len(inside_codes) * self.hidden_modes)

    def amplitudes(self, active, vacuum):
        g = self.basis.n_graph
        local = active[3 * g:][self.local] / self.p_norm
        active_no_outside = np.column_stack(
            [active[z * g:(z + 1) * g][self.graphs] / self.g_norm for z in range(3)]
            + [local[:, 0]] + [local[:, v + 1] for v in self.interior])
        vacuum_modes = np.column_stack([vacuum[z * g:(z + 1) * g][self.graphs] / self.g_norm for z in range(4)])
        return active_no_outside, vacuum_modes, local[:, 1:][:, self.exterior]

    def reduced(self, no_outside, outside=None):
        row_vacuum = self.visible * self.visible_modes
        col_modes = self.hidden * self.hidden_modes
        width = no_outside.shape[1]
        rows = np.repeat(row_vacuum, width)
        cols = (col_modes[:, None] + np.arange(width)).ravel()
        values = no_outside.ravel()
        if outside is not None:
            rows = np.concatenate((rows, (row_vacuum[:, None] + 1 + np.arange(len(self.exterior))).ravel()))
            cols = np.concatenate((cols, np.repeat(col_modes + self.hidden_modes - 1, len(self.exterior))))
            values = np.concatenate((values, outside.ravel()))
        amp = sparse.coo_matrix((values, (rows, cols)), shape=self.shape).tocsr()
        amp.eliminate_zeros()
        return (amp @ amp.conj().T).toarray()

    def distances(self, active, vacuum, expected_outside):
        inside, absent, outside = self.amplitudes(active, vacuum)
        carrier_weight = float(np.sum(np.abs(outside) ** 2))
        assert abs(carrier_weight - expected_outside) < 5.e-10
        rho, sigma = self.reduced(inside, outside), self.reduced(absent)
        assert abs(np.trace(rho) - 1.) < 5.e-10
        assert abs(np.trace(sigma) - 1.) < 5.e-10
        distance = trace_distance(rho - sigma)
        # Nonvacuum exterior carrier block is positive. The exterior-vacuum block is a
        # difference of two low-rank operators on all labelled graph configurations.
        columns = np.column_stack((inside, absent))
        signs = np.array([1] * inside.shape[1] + [-1] * absent.shape[1])
        with_graph = carrier_weight / 2. + signed_low_rank_distance(columns, signs)
        assert carrier_weight <= distance + 5.e-10
        assert distance <= with_graph + 5.e-10 <= 1. + 1.e-9
        return {"all_graph_plus_exterior": with_graph, "exterior_only": distance,
                "exterior_carrier_weight": carrier_weight}
