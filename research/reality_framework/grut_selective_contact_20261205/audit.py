"""Analytic and independently encoded checks of capacity, gates, and evolution."""

from itertools import combinations, product
from math import exp, factorial, pi, sinh, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from model import Apparatus, Frame, HELD_STAGES, Law, PROFILES, evolve, max_entry
from receivers import Input


NATIVE = frozenset(((0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5)))
JOINED = frozenset(((0, 1), (0, 2), (1, 5), (2, 4), (3, 4), (3, 5)))
CORES = frozenset(((0, 1), (3, 4)))
ROOT_ARMS = frozenset(((0, 1), (0, 2)))


def fixed_graph_checks():
    graphs = []
    for e in combinations(combinations(range(6), 2), 6):
        edges = frozenset(e)
        if CORES <= edges and all(sum(i in p for p in edges) == 2 for i in range(6)):
            graphs.append(edges)

    def joins(edges):
        block = {0}
        for _ in range(5):
            block |= {j for i, j in edges if i in block} | {i for i, j in edges if j in block}
        return len(block) == 6

    connected = [e for e in graphs if joins(e)]
    exchange = [e for e in connected if len(NATIVE - e) == 2]
    with_source_links = [e for e in exchange if ROOT_ARMS <= e]
    complete = [e for e in connected if ROOT_ARMS | {(1, 2)} <= e]
    assert [len(x) for x in (graphs, connected, exchange, with_source_links, complete)] == [14, 12, 8, 4, 0]
    assert JOINED in with_source_links

    a = np.zeros((6, 6))
    for i, j in JOINED:
        a[i, j] = a[j, i] = 1.
    eig, v = np.linalg.eigh(a)
    wave = v @ (np.exp(-.5j * pi * eig) * v[0])
    analytic = np.array([1, 1, 1, 4, 1, 1]) / 9.
    error = max(abs(abs(wave) ** 2 - analytic))
    assert error < 1.e-13
    return {"two_regular_configurations": len(graphs), "connected_configurations": len(connected),
            "one_exchange_configurations": len(exchange), "one_exchange_preserving_source_arms": len(with_source_links),
            "connected_preserving_entire_source_triangle": len(complete),
            "all_one_exchange_graphs": [sorted(e) for e in exchange],
            "frozen_conducting_cycle_t_pi_over_two": analytic.tolist(),
            "frozen_cycle_exterior_probability": float(analytic[3:].sum()),
            "cycle_analytic_numeric_error": float(error)}


def encoded_gate_lift(app):
    """Build the physical work-bit and two logical-rail exchange matrices."""
    physical_locals = list(product(range(2), repeat=3))
    index = {z: j for j, z in enumerate(physical_locals)}
    number = len(app.frames)
    clock = app.clock_hamiltonian(Law()).tocoo()
    error = 0.
    for origin in range(2):
        for data in product(range(2), repeat=2):
            for permit, phase_fault in product((False, True), repeat=2):
                row, col, values = [], [], []
                for a, b, amp in zip(clock.row, clock.col, clock.data, strict=True):
                    before, after = app.frames[b].s, app.frames[a].s
                    step = min(before, after) if abs(before - after) == 1 else -1
                    flip = data[origin] if step == 3 else data[1 - origin] if step == 5 else 0
                    for local, (bit, x, y) in enumerate(physical_locals):
                        logical_at_origin = (x, y)[origin]
                        z = (bit ^ (flip if permit else 0), x, y)
                        phase = -1. if phase_fault and step == 3 and logical_at_origin else 1.
                        row.append(a * 8 + index[z])
                        col.append(b * 8 + local)
                        values.append(amp * phase)
                lifted = sparse.coo_matrix((values, (row, col)), shape=(number * 8,) * 2).tocsr()
                row, col, values = [], [], []
                initial = Input(data, (permit, permit))
                for i, frame in enumerate(app.frames):
                    for x, y in product(range(2), repeat=2):
                        bit = initial.work(frame.s, origin)
                        row.append(i * 8 + index[bit, x, y])
                        col.append(i * 4 + 2 * x + y)
                        values.append(-1. if phase_fault and frame.s >= 4 and (x, y)[origin] else 1.)
                include = sparse.coo_matrix((values, (row, col)), shape=(number * 8, number * 4)).tocsr()
                reference = sparse.kron(clock, sparse.eye(4), format="csr")
                error = max(error, max_entry(lifted @ include - include @ reference),
                            max_entry(lifted - lifted.T),
                            max_entry(include.T @ include - sparse.eye(number * 4, format="csr")))
    assert error < 1.e-14
    bell = np.eye(2).flatten() / sqrt(2.)
    normal = np.eye(4) @ bell
    fault = np.kron(np.diag([1., -1.]), np.eye(2)) @ bell
    fidelities = [float(abs(bell @ v) ** 2) for v in (normal, fault)]
    assert np.allclose(fidelities, [1., 0.], atol=1.e-15)
    return {"physical_gate_intertwining_max": error,
            "covers_both_directions_all_data_and_phase_controls": True,
            "reference_identity_fidelity": fidelities[0], "reference_phase_fault_fidelity": fidelities[1]}


def mirror_checks(assisted):
    a = Apparatus(bank=4, readers=2, origin=0, assisted=assisted)
    b = Apparatus(bank=4, readers=2, origin=1, assisted=assisted)
    s = HELD_STAGES + a.n_particle
    site_map = [(p + 3) % 6 if p < 6 else 6 + (p - 6 + a.readers) % (2 * a.readers)
                for p in range(a.n_particle)]
    target = []
    for f in a.frames:
        j = b.index[Frame(f.s, f.clasps[::-1])]
        target.extend(j * s + k for k in range(HELD_STAGES))
        target.extend(j * s + HELD_STAGES + p for p in site_map)
    errors = {}
    for probe in PROFILES:
        h = a.hamiltonian(Law(), probe)
        rhs = b.hamiltonian(Law(), probe)[target, :][:, target]
        start = "stars" if assisted else "mature"
        assert np.array_equal(a.initial(start), b.initial(start)[target])
        errors[probe] = max_entry(h - rhs)
    assert max(errors.values()) < 1.e-14
    return errors


def dense_check():
    app = Apparatus(bank=4, readers=2)
    errors = {}
    for probe in PROFILES:
        h = app.hamiltonian(Law(), probe)
        initial = app.initial("mature")
        states, _ = evolve(h, initial)
        eig, v = np.linalg.eigh(h.toarray())
        dense = v @ (np.exp(-13j * eig) * (v.T @ initial))
        errors[probe] = float(np.linalg.norm(dense - states[26]))
    assert max(errors.values()) < 5.e-10
    return errors


def continuous_bounds():
    app = Apparatus()
    h = app.clock_hamiltonian(Law(native_rate=0.))
    path_indices = [app.index[Frame(s, (2, 2) if s < 3 else (0, 0))] for s in range(46)]
    reference = h[path_indices, :][:, path_indices]
    h_ref = sparse.diags((np.ones(45), np.ones(45)), (-1, 1), shape=(46, 46), format="csr")
    assert max_entry(reference - h_ref) == 0.
    outside = np.array(sorted(set(range(len(app.frames))) - set(path_indices)))
    k = app.clock_hamiltonian(Law(native_rate=.01))[outside, :][:, path_indices]
    norm = max(np.linalg.svd(k.toarray(), compute_uv=False), default=0.)
    assert norm <= sqrt(2.) / 100 + 1.e-14
    t0, t1, kappa = 12., 14., .0062
    wall = t1 * exp(-45. + 2. * t1 * sinh(1.))
    exact_path_amp = sqrt(1. - 18. / t0 ** 2) - wall
    lower = (exact_path_amp - t1 ** 2 * norm ** 2 / 2. - (t1 * kappa) ** 2 / 2.) ** 2
    spectrum = np.arange(1, 47) * pi / 47
    sine = sqrt(2. / 47.) * np.sin(np.outer(np.arange(1, 47), spectrum))
    initial = np.zeros(46)
    initial[0] = 1.
    errors = []
    for t in (12., 13., 14.):
        direct = expm_multiply(-1j * t * reference, initial, traceA=0.)
        eig = sine @ (np.exp(-2j * t * np.cos(spectrum)) * sine[0])
        errors.append(np.linalg.norm(direct - eig))
    assert max(errors) < 5.e-11
    star_step = 2. * sqrt(2.) * .01 * t1
    star_max = (exp(star_step) * star_step ** 4 / factorial(4)) ** 2
    return {"interval": [t0, t1], "finite_bank_end_allowance": wall,
            "certified_joint_archived_and_no_exterior_ordinary_carrier": lower,
            "certified_full_work_and_pairs_ordinary_trace_distance_upper": t1 * kappa,
            "certified_ordinary_exterior_carrier_upper": (t1 * kappa) ** 2,
            "native_off_block_norm": float(norm), "clock_path_sine_error": float(max(errors)),
            "incomplete_stars_archive_probability_upper": star_max}


def graph_audit(app):
    h = app.clock_hamiltonian(Law()).tocoo()
    counter = 0
    for a, b in zip(h.row, h.col, strict=True):
        f, g = app.frames[a], app.frames[b]
        graph_f, graph_g = app.graph(f), app.graph(g)
        assert CORES <= graph_f and CORES <= graph_g and 0 <= min(app.stock[f]) <= max(app.stock[f]) <= 2
        assert sum(app.stock[f]) + 2 * len(graph_f) == 12
        if f.joined != g.joined:
            assert set(graph_f) | set(graph_g) == set(NATIVE) | set(JOINED)
            assert app.stock[f] == app.stock[g] == (0, 0, 0, 0, 0, 0)
            counter += 1
    assert counter == 2
    return {"clock_frames": len(app.frames), "exchange_directions": counter,
            "capacity_checked_for_all_edges": True, "both_core_occupations_invariant": True}


def assisted_path_check(app):
    h = app.clock_hamiltonian(Law(native_rate=0.))
    stages = [(0, 0), (1, 0), (2, 0), (2, 0), (2, 1), (2, 2), (2, 2), (2, 2), (2, 2)]
    path = [app.index[Frame(i - 6, phase)] for i, phase in enumerate(stages)]
    path.extend(app.index[Frame(s, (0, 0))] for s in range(3, 6 + app.bank))
    outside = [i for i in range(h.shape[0]) if i not in path]
    expected = sparse.diags((np.ones(len(path) - 1),) * 2, (-1, 1), format="csr")
    assert max_entry(h[path, :][:, path] - expected) == 0.
    assert max_entry(h[outside, :][:, path]) == 0.
    return {"unit_path_dimension_when_spontaneous_rate_zero": len(path),
            "writes_and_reservations": 4, "assisted_steps_before_original_approach": 6}


def run_audit():
    primary, assisted = Apparatus(), Apparatus(assisted=True)
    return {"graph_support": fixed_graph_checks(), "physical_gate_lift": encoded_gate_lift(primary),
            "assisted_physical_gate_lift": encoded_gate_lift(assisted),
            "label_mirror": mirror_checks(False), "assisted_label_mirror": mirror_checks(True),
            "assisted_path_check": assisted_path_check(assisted), "dense_sparse_vector_error_t13": dense_check(),
            "bounds": continuous_bounds(), "graph_and_capacity_audit": graph_audit(primary),
            "assisted_graph_and_capacity_audit": graph_audit(assisted)}
