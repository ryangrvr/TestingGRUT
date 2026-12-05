"""Independent labelled generator, receiver audit, and exact support tests."""

from collections import deque
from itertools import combinations, product
from math import factorial, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from colored_graph import Basis, HELD
from dynamics import PROBES, Operators, absmax, evolve
from receiver import Receiver, trace_distance


def labelled_generator(basis, arm, probe, *, weak, transport, repair, vacuum):
    n, c = basis.n, basis.capacity
    edge_pairs = list(combinations(range(n), 2))
    pairs = dict(zip(edge_pairs, range(len(edge_pairs)), strict=True))
    graphs = {}
    for label in product(range(4), repeat=len(pairs)):
        degree = [sum(label[j] != 0 for j, edge in enumerate(edge_pairs) if v in edge) for v in range(n)]
        if max(degree) <= c:
            graphs[label] = degree
    device_states = [(z, HELD) for z in range(4)]
    if not vacuum:
        device_states += [(3, p) for p in range(n)]
    states = [(g, z, p) for g in graphs for z, p in device_states]
    index = {s: i for i, s in enumerate(states)}
    row, column, data = [], [], []
    j1, j2 = PROBES[probe]
    for i, (g, z, p) in enumerate(states):
        def add(graph, stage, site, amplitude=1.):
            if amplitude:
                row.append(index[graph, stage, site])
                column.append(i)
                data.append(amplitude)

        def edge_state(j, k):
            return g[pairs[tuple(sorted((j, k)))]] if j != k else 0

        d = graphs[g]
        adjacent = np.array([[edge_state(j, k) >= 2 for k in range(n)] for j in range(n)], dtype=int)
        paths = adjacent @ adjacent
        for e, (j, k) in enumerate(edge_pairs):
            stage = g[e]
            for target in (stage - 1, stage + 1):
                if not 0 <= target <= 3:
                    continue
                step = min(stage, target)
                amplitude = 1.
                if step == 0:
                    if stage == 0 and max(d[j], d[k]) == c:
                        continue
                    other = min(d[j], d[k]) - int(stage != 0)
                    amplitude = float(arm == "unrestricted" or other == 0) / sqrt(n - 1)
                    if arm != "witness_cut":
                        amplitude += .5 * paths[j, k]
                elif step == 2 and not transport:
                    continue
                add(g[:e] + (target,) + g[e + 1:], z, p, amplitude)
        if p == HELD:
            if z == 0:
                add(g, 1, HELD)
            elif z == 1:
                add(g, 0, HELD)
                if repair and adjacent[0].sum() == c:
                    add(g, 2, HELD)
            elif z == 2:
                if repair and adjacent[0].sum() == c:
                    add(g, 1, HELD)
                add(g, 3, HELD)
            else:
                add(g, 2, HELD)
                if not vacuum:
                    add(g, 3, 0)
        else:
            if p == 0:
                add(g, 3, HELD)
            for end in range(n):
                if end != p:
                    rate = j1 * adjacent[p, end] + j2 * paths[p, end]
                    if weak and edge_state(p, end) == 0 and d[p] < c and d[end] < c:
                        rate += 1. / (n - 1)
                    add(g, 3, end, rate)
    h = sparse.coo_matrix((data, (row, column)), shape=(len(index),) * 2).tocsr()

    # Build the inclusion independently from the listed microscopic labels.
    column, data = [], []
    for g, z, p in states:
        mask = sum(1 << e for e, phase in enumerate(g) if phase)
        code = sum(phase << (2 * e) for e, phase in enumerate(g))
        idx, map_base, map_code = basis.lookup(mask, code)
        if z < 3 or vacuum:
            column.append(z * basis.n_graph + idx)
            data.append(1. / sqrt(basis.graph_weights[idx]))
        else:
            pos = basis.local_index(idx, p, map_base, map_code)
            column.append(3 * basis.n_graph + pos)
            data.append(1. / sqrt(basis.probe_weights[pos]))
    dimension = 4 * basis.n_graph if vacuum else basis.size
    inclusion = sparse.coo_matrix((data, (np.arange(len(states)), column)), shape=(len(states), dimension)).tocsr()
    return h, inclusion, states


def direct_exterior(states, wave, edges, exterior):
    """Explicit grouping into exterior and environment keys for the small oracle."""
    keep = [i for i, (a, b) in enumerate(edges) if a in exterior and b in exterior]
    hidden = [i for i in range(len(edges)) if i not in keep]
    outside_modes = (HELD, *exterior)
    visible = {g + (p,): i for i, (g, p) in
               enumerate(product(product(range(4), repeat=len(keep)), outside_modes))}
    grouped = {}
    for (g, z, p), amplitude in zip(states, wave, strict=True):
        outer = p if p in exterior else HELD
        flag = HELD - 1 if p in exterior else p
        invisible = tuple(g[i] for i in hidden), z, flag
        if invisible not in grouped:
            grouped[invisible] = np.zeros(len(visible), dtype=complex)
        grouped[invisible][visible[tuple(g[i] for i in keep) + (outer,)]] += amplitude
    factors = np.column_stack(list(grouped.values()))
    return factors @ factors.conj().T


def labelled_audit():
    ext = (2, 3)
    b = Basis(4, 2, ((0,), (1,), ext))
    ops = Operators(b, exterior=ext)
    receiver = Receiver(b, ext)
    cases = {
        "guarded": ("singleton_witness", "edge", True, True, True),
        "unrestricted": ("unrestricted", "edge_and_relay", False, True, True),
        "witness_cut": ("witness_cut", "edge", True, True, True),
        "repair_and_transport_cut": ("singleton_witness", "edge_and_relay", True, False, False),
    }
    results = {}
    for name, (arm, probe, weak, transport, repair) in cases.items():
        settings = {"weak": weak, "transport": transport, "repair": repair}
        runs, amplitudes, exterior = {}, [], []
        for vacuum in (False, True):
            full, include, labels = labelled_generator(b, arm, probe, **settings, vacuum=vacuum)
            reduced = ops.hamiltonian(arm, probe, **settings, vacuum=vacuum)
            intertwining = absmax(full @ include - include @ reduced)
            inclusion_error = absmax(include.T @ include - sparse.eye(include.shape[1], format="csr"))
            assert max(intertwining, inclusion_error, absmax(full - full.T)) < 1.e-12
            start = ops.initial("one_reservation", vacuum=vacuum)
            expected = expm_multiply(-4j * full, include @ start, traceA=-4j * full.diagonal().sum())
            actual = expm_multiply(-4j * reduced, start, traceA=-4j * reduced.diagonal().sum())
            evolution_error = float(np.linalg.norm(include @ actual - expected))
            assert evolution_error < 5.e-9
            amplitudes.append(actual)
            exterior.append(direct_exterior(labels, expected, b.edges, ext))
            runs["vacuum" if vacuum else "active"] = {
                "labelled_dimension": full.shape[0], "reduced_dimension": reduced.shape[0],
                "intertwining_max_error": intertwining, "orthonormality_max_error": inclusion_error,
                "evolved_vector_error_t4": evolution_error,
            }
        at = float(ops.scores(amplitudes[0][None, :])["exterior_delivery"][0])
        d = receiver.distances(*amplitudes, at)["exterior_only"]
        ext_error = abs(d - trace_distance(exterior[0] - exterior[1]))
        assert ext_error < 5.e-9
        results[name] = runs | {"exterior_trace_distance_error_t4": ext_error}
    return results


def core_support(arm, *, fixed):
    """Closure under capacity moves, granting every occupied wedge a written phase."""
    edges = list(combinations(range(6), 2))
    index = {e: j for j, e in enumerate(edges)}
    blocked = {index[e] for e in fixed}
    start = sum(1 << j for j, (u, v) in enumerate(edges) if u // 3 == v // 3)
    frontier, reached, joins = deque([start]), {start}, set()
    while frontier:
        mask = frontier.popleft()
        adj = [set() for _ in range(6)]
        for j, (u, v) in enumerate(edges):
            if (mask >> j) & 1:
                adj[u].add(v)
                adj[v].add(u)
        component, explore = {0}, deque([0])
        while explore:
            for other in adj[explore.popleft()] - component:
                component.add(other)
                explore.append(other)
        if len(component) == 6:
            joins.add(mask)
        for j, (u, v) in enumerate(edges):
            if j in blocked:
                continue
            edge = int(v in adj[u])
            degree_u, degree_v = len(adj[u]), len(adj[v])
            if not edge and max(degree_u, degree_v) == 2:
                continue
            if arm != "unrestricted" and min(degree_u, degree_v) > edge and not (adj[u] & adj[v]):
                continue
            new = mask ^ (1 << j)
            if new not in reached:
                reached.add(new)
                frontier.append(new)
    return reached, joins


def core_cut_audit():
    fixed = ((0, 1), (3, 4))
    guarded, guarded_joins = core_support("singleton_witness", fixed=fixed)
    unrestricted, unrestricted_joins = core_support("unrestricted", fixed=fixed)
    assert not guarded_joins and unrestricted_joins and guarded <= unrestricted
    basis = Basis(6, 2, ((0,), (1,), (2,), (3, 4), (5,)), invariant_masks=unrestricted)
    ops = Operators(basis, exterior=(3, 4, 5), fixed=fixed)
    outputs = {}
    for arm, reached, joins in (("singleton_witness", guarded, guarded_joins),
                                ("unrestricted", unrestricted, unrestricted_joins)):
        h = ops.hamiltonian(arm, "edge")
        states, errors = evolve(h, ops.initial("triangles_away"), absolute=(8,))
        scores = ops.scores(states)
        if arm == "singleton_witness":
            assert np.all(scores["joined_occupied"] == 0.)
        else:
            assert scores["joined_occupied"].max() > 0.
        assert np.array_equal(scores["joined_occupied"], scores["joined_with_both_core_bonds"])
        outputs[arm] = {"available_occupation_masks": len(reached), "joined_support_masks": len(joins),
                        "joined_occupied": scores["joined_occupied"].tolist(),
                        "occupied_cross": scores["occupied_cross"].tolist(),
                        "exterior_delivery": scores["exterior_delivery"].tolist()} | errors
    return outputs


def taylor_support():
    b = Basis(6, 2, ((0,), (1, 2), (3, 4, 5)))
    ops = Operators(b, exterior=(3, 4, 5))
    start = ops.initial("triangles_away", launched=True)
    cross = np.concatenate((np.tile(ops.cross, 3), ops.cross[b.graph_index_for_probe]))
    outside = np.concatenate((np.zeros(3 * b.n_graph, dtype=bool), ops.outside))
    outputs = {}
    for arm, weak, expected_cross, expected_out in (
        ("singleton_witness", True, 10, 7), ("singleton_witness", False, 10, 12),
        ("unrestricted", True, 7, 7), ("unrestricted", False, 7, 9),
        ("witness_cut", True, None, None),
    ):
        h = ops.hamiltonian(arm, "edge", weak=weak)
        assert np.min(h.data, initial=0.) >= 0.
        state = start.copy()
        first, support = {}, {}
        for power in range(13):
            for name, observable in (("cross_reservation", cross), ("exterior_arrival", outside)):
                count = int(np.count_nonzero(state[observable]))
                support.setdefault(name, []).append(count)
                if count and name not in first:
                    first[name] = {"amplitude_order": power, "probability_order": 2 * power,
                                   "leading_probability_coefficient": float(np.vdot(state[observable], state[observable]))
                                   / factorial(power) ** 2}
            state = h @ state
        assert first.get("cross_reservation", {}).get("amplitude_order") == expected_cross
        assert first.get("exterior_arrival", {}).get("amplitude_order") == expected_out
        outputs[f"{arm}/{'screened' if weak else 'contact_only'}"] = {
            "first_nonzero": first, "support_counts_H_power_0_through_12": support}
    return outputs


def audit():
    out = {"labelled": labelled_audit(), "fixed_core": core_cut_audit()}
    print("labelled and fixed-core audits passed", flush=True)
    out["first_nonzero_taylor_order"] = taylor_support()
    print("Taylor support audit passed", flush=True)
    return out
