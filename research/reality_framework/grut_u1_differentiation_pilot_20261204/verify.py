"""Full labelled matrix and reduced-density oracle for the small fixtures."""

from itertools import combinations
from math import sqrt

import numpy as np
from scipy.sparse import csr_matrix, eye
from scipy.sparse.linalg import expm_multiply

from pilot import Basis, ExteriorReceiver, Operators, TOL, initial


N = 4
PAIRS = tuple(combinations(range(N), 2))
RATE = 1 / sqrt(N - 1)


def explicit_hamiltonian(cap, profile, unpaired, empty_carrier, repair=True):
    graphs = []
    for k in range(len(PAIRS) + 1):
        for selected in combinations(PAIRS, k):
            if all(sum(i in edge for edge in selected) <= cap for i in range(N)):
                graphs.append(frozenset(selected))
    states = [(graph, stage, -1) for graph in graphs for stage in range(4)]
    if not empty_carrier:
        states.extend((graph, 3, at) for graph in graphs for at in range(N))
    index = {state: i for i, state in enumerate(states)}
    h = np.zeros((len(states), len(states)))
    a, b = profile
    for i, (graph, stage, p) in enumerate(states):
        for edge in PAIRS:
            lookup = (graph ^ {edge}, stage, p)
            if lookup in index:
                h[index[lookup], i] += RATE
        if p == -1:
            if stage in (0, 1):
                h[index[graph, 1 - stage, p], i] += 1.
            if repair and stage in (1, 2) and sum(0 in e for e in graph) == cap:
                h[index[graph, 3 - stage, p], i] += 1.
            if stage in (2, 3):
                h[index[graph, 5 - stage, p], i] += 1.
            if stage == 3 and not empty_carrier:
                h[index[graph, stage, 0], i] += 1.
        else:
            if p == 0:
                h[index[graph, stage, -1], i] += 1.
            for q in set(range(N)) - {p}:
                connection = tuple(sorted((p, q))) in graph
                walks = sum(tuple(sorted((p, mid))) in graph and tuple(sorted((q, mid))) in graph
                            for mid in set(range(N)) - {p, q})
                intensity = a * connection + b * walks
                accessible = all(sum(v in edge for edge in graph) < cap for v in (p, q))
                if not connection and (unpaired == "unscreened" or
                                       (unpaired == "screened" and accessible)):
                    intensity += 1 / (N - 1)
                h[index[graph, stage, q], i] += intensity
    assert np.max(abs(h - h.T)) < 1e-14
    return csr_matrix(h), states


def embed(basis, states, dimension, empty_carrier):
    indices, weights = [], []
    for graph, stage, p in states:
        mask = sum(1 << i for i, edge in enumerate(PAIRS) if edge in graph)
        g, marked = basis.indices(mask, p)
        if stage < 3 or empty_carrier:
            indices.append(stage * basis.n_graph + g)
            weights.append(basis.graph_weights[g])
        else:
            indices.append(3 * basis.n_graph + marked)
            weights.append(basis.probe_weights[marked])
    return csr_matrix((1 / np.sqrt(weights), (np.arange(len(states)), indices)),
                      shape=(len(states), dimension))


def direct_receiver(states, vector, graph_ids, outside):
    slots = {p: i + 1 for i, p in enumerate(outside)}
    rows = len(graph_ids) * (len(outside) + 1)
    environment = {}
    matrix = np.zeros((rows, (N + 2) * 4), dtype=complex)
    for (graph, stage, p), amplitude in zip(states, vector, strict=True):
        receiver = slots.get(p, 0)
        kept = graph_ids[graph] * (len(outside) + 1) + receiver
        key = (stage, -2 if receiver else p)
        removed = environment.setdefault(key, len(environment))
        matrix[kept, removed] = amplitude
    return matrix @ matrix.conj().T


def labelled_oracle():
    comparisons, max_intertwining, max_propagation, max_effect = 0, 0., 0., 0.
    for cap in (2, 3):
        basis = Basis(N, cap, ((0,), (1,), (2, 3)))
        operators = Operators(basis)
        for name, rates in (("edge", (1., 0.)), ("edge_and_relay", (.6, .16))):
            for arm in ("screened", "unscreened", "contact_only"):
                for vacuum in (False, True):
                    h = operators.hamiltonian(name, arm, vacuum=vacuum)
                    ref, states = explicit_hamiltonian(cap, rates, arm, vacuum)
                    mapping = embed(basis, states, h.shape[0], vacuum)
                    ortho = mapping.T @ mapping - eye(h.shape[0])
                    assert not ortho.nnz or np.max(np.abs(ortho.data)) < TOL
                    residual = ref @ mapping - mapping @ h
                    if residual.nnz:
                        max_intertwining = max(max_intertwining, float(np.max(np.abs(residual.data))))
                    for prep in ("blank", "one_bond"):
                        state = initial(basis, prep, h.shape[0], None)
                        nominal = expm_multiply(-3.5j * h, state)
                        physical = expm_multiply(-3.5j * ref, mapping @ state)
                        max_propagation = max(max_propagation,
                                              float(np.linalg.norm(mapping @ nominal - physical)))
                    comparisons += 1
        receiver = ExteriorReceiver(operators, {0, 1})
        active_h = operators.hamiltonian("edge", "screened")
        empty_h = operators.hamiltonian("edge", "screened", vacuum=True)
        nominal = expm_multiply(-3.5j * active_h, initial(basis, "blank", active_h.shape[0], None))
        empty = expm_multiply(-3.5j * empty_h, initial(basis, "blank", empty_h.shape[0], None))
        raw = np.abs(nominal[3 * basis.n_graph:][receiver.external]) ** 2
        actual = receiver.distance(nominal, empty, raw.sum())
        _, active_states = explicit_hamiltonian(cap, (1., 0.), "screened", False)
        _, empty_states = explicit_hamiltonian(cap, (1., 0.), "screened", True)
        graphs = {graph: j for j, (graph, _, _) in enumerate(empty_states[::4])}
        state_one = embed(basis, active_states, active_h.shape[0], False) @ nominal
        state_zero = embed(basis, empty_states, empty_h.shape[0], True) @ empty
        delta = (direct_receiver(active_states, state_one, graphs, (2, 3))
                 - direct_receiver(empty_states, state_zero, graphs, (2, 3)))
        expected = np.abs(np.linalg.eigvalsh(delta)).sum() / 2
        max_effect = max(max_effect, abs(float(expected) - actual))
    assert max(max_intertwining, max_propagation, max_effect) < TOL
    return {"matrix_comparisons": comparisons, "max_matrix_intertwiner_error": max_intertwining,
            "max_state_error": max_propagation, "max_receiver_distance_error": max_effect}
