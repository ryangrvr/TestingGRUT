"""Finite stationary Hamiltonian for growth, acknowledgment, and release."""

import argparse
from dataclasses import dataclass
from itertools import product
import json
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix, csr_matrix, kron
from scipy.sparse.linalg import expm_multiply


AVAILABLE, PARKED, UNSEATED, SEATED = range(4)
UNRESOLVED, FORWARD, BACKWARD, CHECKED = range(4)
TOLERANCE = 1e-10
TIME_RATIOS = (0.25, 0.5, 0.75, 1., 1.25, 1.5, 2., 3., 4.)
YIELD_TIMES = (0.75, 1., 1.25)
SEED = 20261203


class State(NamedTuple):
    site: tuple[int, ...]
    edge: tuple[int, ...]
    receipts: int = 0
    acted: bool = False
    audit: int = 0
    carrier: int = -1

    def certified(self, vertex):
        return bool(self.receipts & (1 << vertex))


@dataclass(frozen=True)
class Host:
    n: int
    bonds: tuple[tuple[int, int], ...]

    def __post_init__(self):
        assert self.n > 0
        assert len(set(self.bonds)) == len(self.bonds)
        assert all(0 <= u < v < self.n for u, v in self.bonds)
        assert max(sum(i in pair for pair in self.bonds) for i in range(self.n)) <= 4

    def root_component(self):
        reached = {0}
        for _ in range(self.n - 1):
            for i, j in self.bonds:
                if i in reached or j in reached:
                    reached.update((i, j))
        return reached


@dataclass(frozen=True)
class Rates:
    join: tuple[float, ...]
    contact: tuple[float, ...]
    work: tuple[float, ...]
    ack: tuple[float, ...]
    act: float = 1.

    @classmethod
    def uniform(cls, host):
        return cls((1.,) * len(host.bonds), (1.,) * len(host.bonds),
                   (1.,) * host.n, (1.,) * host.n)

    @classmethod
    def varied(cls, host, rng):
        def calibrated(size):
            return tuple(float(x) for x in rng.uniform(0.8, 1.2, size))
        return cls(calibrated(len(host.bonds)), calibrated(len(host.bonds)),
                   calibrated(host.n), calibrated(host.n), calibrated(1)[0])


@dataclass(frozen=True)
class Controls:
    parking_site: int = -1
    parking_rate: float = 0.
    release_parent_guard: bool = True
    work_guard: bool = True
    audit_site: int = -1
    restoration_rate: float = 1.
    coupled_work: bool = False
    carry_output: bool = False


def path(n):
    return Host(n, tuple((i, i + 1) for i in range(n - 1)))


def blank(host, parked=()):
    site = (UNSEATED,) + tuple(PARKED if i in parked else AVAILABLE for i in range(1, host.n))
    return State(site, (UNRESOLVED,) * len(host.bonds))


def mature_on_path(host):
    return State((SEATED,) * host.n, (FORWARD,) * len(host.bonds),
                 (1 << host.n) - 1, True)


def replace(values, index, value):
    return values[:index] + (value,) + values[index + 1:]


def local_records(host, state):
    """Read the edge registers incident to each vertex."""
    parents = [[] for _ in range(host.n)]
    children = [[] for _ in range(host.n)]
    unresolved = [0] * host.n
    port_count = [0] * host.n
    for (u, v), edge in zip(host.bonds, state.edge, strict=True):
        port_count[u] += 1
        port_count[v] += 1
        if edge == FORWARD:
            parents[v].append(u)
            children[u].append(v)
        elif edge == BACKWARD:
            parents[u].append(v)
            children[v].append(u)
        elif edge == UNRESOLVED:
            unresolved[u] += 1
            unresolved[v] += 1
    return parents, children, unresolved, port_count


def local_work(state, i, controls):
    mode = state.site[i]
    if mode < UNSEATED or (controls.work_guard and state.certified(i)):
        return
    if i != controls.audit_site or state.audit == 0:
        other = UNSEATED if mode == SEATED else SEATED
        yield state._replace(site=replace(state.site, i, other)), 1.
    if i != controls.audit_site:
        return
    if state.audit == 0 and mode == SEATED:
        yield state._replace(site=replace(state.site, i, UNSEATED), audit=1), 1.
    elif state.audit == 1 and mode == UNSEATED:
        seated = state._replace(site=replace(state.site, i, SEATED))
        yield seated._replace(audit=0), 1.
        yield seated._replace(audit=2), controls.restoration_rate
    elif state.audit == 2 and mode == SEATED:
        yield state._replace(site=replace(state.site, i, UNSEATED), audit=1), controls.restoration_rate


def transitions(host, state, rates, controls):
    """Apply local matrix elements. Every legal edge is emitted at both ends."""
    parents, children, unresolved, ports = local_records(host, state)
    for k, (u, v) in enumerate(host.bonds):
        if state.certified(u) or state.certified(v):
            continue
        edge = state.edge[k]
        if edge in (UNRESOLVED, CHECKED) and min(state.site[u], state.site[v]) >= UNSEATED:
            checked = CHECKED if edge == UNRESOLVED else UNRESOLVED
            yield state._replace(edge=replace(state.edge, k, checked)), rates.contact[k]
        for parent, child, direction in ((u, v, FORWARD), (v, u, BACKWARD)):
            if child == 0 or state.site[parent] < UNSEATED:
                continue
            if edge == UNRESOLVED and state.site[child] == AVAILABLE and unresolved[child] == ports[child]:
                yield state._replace(site=replace(state.site, child, UNSEATED),
                                     edge=replace(state.edge, k, direction)), rates.join[k]
            if edge == direction and state.site[child] == UNSEATED and unresolved[child] == ports[child] - 1:
                yield state._replace(site=replace(state.site, child, AVAILABLE),
                                     edge=replace(state.edge, k, UNRESOLVED)), rates.join[k]

    for i, mode in enumerate(state.site):
        if i == controls.parking_site and mode in (AVAILABLE, PARKED) and not state.certified(i):
            yield state._replace(site=replace(state.site, i, 1 - mode)), controls.parking_rate

        if not controls.coupled_work:
            for target, factor in local_work(state, i, controls):
                yield target, rates.work[i] * factor

        can_seat = controls.coupled_work and mode == UNSEATED and not state.certified(i)
        can_unseat = mode == SEATED and (not controls.coupled_work or state.certified(i))
        if not (can_seat or can_unseat) or unresolved[i] or not all(state.certified(j) for j in children[i]):
            continue
        if i == 0:
            if parents[i] or state.acted:
                continue
        elif len(parents[i]) != 1 or (controls.release_parent_guard and state.certified(parents[i][0])):
            continue
        target = state._replace(receipts=state.receipts ^ (1 << i))
        if controls.coupled_work:
            target = target._replace(site=replace(state.site, i, SEATED if can_seat else UNSEATED))
        yield target, rates.ack[i]

    if not controls.carry_output and state.certified(0):
        yield state._replace(acted=not state.acted), rates.act
    elif controls.carry_output and state.certified(0):
        if not state.acted:
            # A clear local latch means the single excitation is still in the root port.
            assert state.carrier == -1
            yield state._replace(acted=True, carrier=0), rates.act
        elif state.acted and state.carrier == 0:
            yield state._replace(acted=False, carrier=-1), rates.act

    if controls.carry_output and state.carrier >= 0:
        for neighbor in parents[state.carrier] + children[state.carrier]:
            yield state._replace(carrier=neighbor), 1.


def stock(state):
    return sum(mode < UNSEATED for mode in state.site[1:]) + sum(
        edge in (FORWARD, BACKWARD) for edge in state.edge
    )


def valid_sector(host, state):
    """Independent global audit. No transition is selected using this predicate."""
    counts = local_records(host, state)
    parents, children, unresolved, _ = counts
    attached = {i for i, mode in enumerate(state.site) if mode >= UNSEATED}
    if 0 not in attached or parents[0] or (state.acted and not state.certified(0)):
        return False
    if any(len(parents[i]) != (i in attached) for i in range(1, host.n)):
        return False
    for (u, v), edge in zip(host.bonds, state.edge, strict=True):
        if edge != UNRESOLVED and (u not in attached or v not in attached):
            return False
    reached, queue = {0}, [0]
    for i in queue:
        for j in children[i]:
            if j in reached:
                return False
            reached.add(j)
            queue.append(j)
    if reached != attached:
        return False
    return all(
        not state.certified(i) or (
            state.site[i] == SEATED and not unresolved[i]
            and all(state.certified(j) for j in children[i])
        )
        for i in range(host.n)
    )


class Sector(NamedTuple):
    states: list[State]
    h: csr_matrix
    distance: np.ndarray


def reachable(host, initial, rates=None, controls=Controls()):
    if rates is None:
        rates = Rates.uniform(host)
    states, index, levels = [initial], {initial: 0}, [0]
    rows, cols, data = [], [], []
    for i, state in enumerate(states):
        for target, rate in transitions(host, state, rates, controls):
            if rate == 0:
                continue
            j = index.get(target)
            if j is None:
                j = len(states)
                index[target] = j
                states.append(target)
                levels.append(levels[i] + 1)
            rows.append(i)
            cols.append(j)
            data.append(rate)
    h = coo_matrix((data, (rows, cols)), shape=(len(states), len(states))).tocsr()
    h.eliminate_zeros()
    assert (h - h.T).nnz == 0
    assert len(set(map(stock, states))) == 1
    return Sector(states, h, np.array(levels))


def folded_projection(row, indices):
    return np.column_stack([np.abs(row[:, mask])**2 @ np.ones(np.count_nonzero(mask))
                            for mask in indices])


def effects(host, states):
    component = host.root_component()
    bond_indices = [k for k, (i, _) in enumerate(host.bonds) if i in component]
    names = ("all_attached", "root_ready", "acted", "stale_ready",
             "stale_action", "branching_and_attached", "branching_and_acted", "renewed")
    records = [[] for _ in names]
    orientations = set()
    for state in states:
        attached = all(state.site[i] >= UNSEATED for i in component)
        ready = state.certified(0)
        incomplete = any(state.site[i] != SEATED for i in component) or any(
            state.edge[k] == UNRESOLVED for k in bond_indices
        )
        degrees = [0] * host.n
        for (u, v), edge in zip(host.bonds, state.edge, strict=True):
            if edge in (FORWARD, BACKWARD):
                degrees[u] += 1
                degrees[v] += 1
        branching = max(degrees) >= 3
        if state.acted:
            orientations.add(tuple(e if e in (FORWARD, BACKWARD) else 0 for e in state.edge))
        values = (attached, ready, state.acted, ready and incomplete, state.acted and incomplete,
                  attached and branching, state.acted and branching, state.acted and state.audit == 2)
        for column, value in zip(records, values, strict=True):
            column.append(value)
    return dict(zip(names, (np.array(x, dtype=bool) for x in records), strict=True)), len(orientations)


def evolution(sector, size):
    initial = np.zeros(len(sector.states), dtype=complex)
    initial[0] = 1.
    rows = expm_multiply(-1j * sector.h, initial, start=0, stop=4 * size, num=17, traceA=0.)
    assert np.max(np.abs(np.sum(np.abs(rows)**2, axis=1) - 1)) < TOLERANCE
    return rows[[int(4 * r) for r in TIME_RATIOS]]


def analyse(host, sector):
    masks, tree_count = effects(host, sector.states)
    obs = evolution(sector, host.n)
    probs = folded_projection(obs, masks.values())
    rows = [{"t_over_N": c, **dict(zip(masks, map(float, p), strict=True))}
            for c, p in zip(TIME_RATIOS, probs, strict=True)]
    return {
        "vertices": host.n, "potential_edges": len(host.bonds), "states": len(sector.states),
        "carried_stock": stock(sector.states[0]), "actuated_trees": tree_count,
        "support": {key: bool(mask.any()) for key, mask in masks.items()},
        "first_order": {key: int(sector.distance[mask].min()) if mask.any() else None
                        for key, mask in masks.items()},
        "samples": rows,
    }


def nominal(host, rates=None):
    sector = reachable(host, blank(host), rates)
    assert all(valid_sector(host, s) for s in sector.states)
    outcome = analyse(host, sector)
    assert not outcome["support"]["stale_ready"]
    assert outcome["first_order"]["acted"] == len(host.bonds) + 2 * host.n + 1
    scores = [row["acted"] for row in outcome["samples"] if row["t_over_N"] in YIELD_TIMES]
    outcome["registered_minimum_actuation"] = min(scores)
    outcome["finite_yield_gate"] = min(scores) >= 0.1 if host.n >= 4 else None
    return outcome, sector


def tensor_oracle(sector):
    """Complete two-site tensor product built from local operators."""
    sizes = (4, 4, 4, 2, 2, 2)
    identity = {d: np.eye(d) for d in (2, 4)}

    def matrix_unit(d, i, j):
        return np.outer(identity[d][i], identity[d][j])

    def level(d, i):
        return matrix_unit(d, i, i)

    def embed(*pairs):
        factors = dict(pairs)
        full = csr_matrix([[1.]])
        for i, size in enumerate(sizes):
            full = kron(full, factors.get(i, identity[size]), format="csr")
        return full

    zero = level(2, 0)
    one = level(2, 1)
    seated = level(4, SEATED)
    attached = seated + level(4, UNSEATED)
    stock_to_seat = matrix_unit(4, SEATED, UNSEATED)
    bit_raise = matrix_unit(2, 1, 0)
    forward = level(4, FORWARD)
    checked = level(4, CHECKED)

    half = (
        embed((0, attached), (1, matrix_unit(4, UNSEATED, AVAILABLE)),
              (2, matrix_unit(4, FORWARD, UNRESOLVED)), (3, zero), (4, zero))
        + embed((0, attached), (1, attached), (2, matrix_unit(4, CHECKED, UNRESOLVED)),
                (3, zero), (4, zero))
        + embed((0, stock_to_seat), (3, zero))
        + embed((1, stock_to_seat), (4, zero))
        + embed((0, seated), (2, forward), (3, bit_raise), (4, one), (5, zero))
        + embed((0, seated), (2, checked), (3, bit_raise), (5, zero))
        + embed((1, seated), (2, forward), (3, zero), (4, bit_raise))
        + embed((3, one), (5, bit_raise))
    )
    h = half + half.T
    dimensions = int(np.prod(sizes))
    all_stock = np.array([int(s1 < UNSEATED) + int(e in (FORWARD, BACKWARD))
                          for _, s1, e, _, _, _ in product(*(range(d) for d in sizes))])
    rows, cols = h.nonzero()
    assert np.array_equal(all_stock[rows], all_stock[cols])
    indices = [int(np.ravel_multi_index((s.site[0], s.site[1], s.edge[0],
                                       int(s.certified(0)), int(s.certified(1)), int(s.acted)), sizes))
               for s in sector.states]
    exterior = np.setdiff1d(np.arange(dimensions), indices)
    block = h[indices, :][:, indices]
    residual = float(np.max(np.abs((block - sector.h).data), initial=0.))
    assert h[exterior, :][:, indices].nnz == 0 and residual < 1e-12

    eigenvalues, eigenvectors = eigh(block.toarray())
    weights = eigenvectors[0, :]
    exact = eigenvectors @ (np.exp(-1j * 2 * eigenvalues) * weights)
    computed = evolution(sector, 2)[TIME_RATIOS.index(1.)]
    propagation_error = float(np.linalg.norm(exact - computed))
    assert propagation_error < 1e-12
    return {"tensor_dimension": dimensions, "accessible_dimension": len(indices),
            "unlisted_tensor_hops": 0, "block_error": residual,
            "independent_evolution_residual": propagation_error}


def named_controls():
    host = path(4)
    cut = Rates.uniform(host)
    cut = Rates(cut.join, cut.contact, cut.work, replace(cut.ack, 3, 0.))
    tests = {
        "parked": (blank(host, (3,)), None, Controls()),
        "delayed": (blank(host, (3,)), None, Controls(parking_site=3, parking_rate=0.25)),
        "acknowledgment_cut": (blank(host), cut, Controls()),
        "unguarded_withdrawal": (blank(host), None, Controls(release_parent_guard=False)),
        "unguarded_work": (blank(host), None, Controls(work_guard=False)),
    }
    outcomes = {}
    for name, (initial, rates, controls) in tests.items():
        sector = reachable(host, initial, rates, controls)
        outcomes[name] = analyse(host, sector)
    assert not outcomes["parked"]["support"]["root_ready"]
    assert not outcomes["acknowledgment_cut"]["support"]["root_ready"]
    assert outcomes["acknowledgment_cut"]["support"]["all_attached"]
    assert outcomes["delayed"]["support"]["acted"] and not outcomes["delayed"]["support"]["stale_ready"]
    for name in ("unguarded_withdrawal", "unguarded_work"):
        assert outcomes[name]["support"]["stale_action"]

    disconnected = Host(5, host.bonds)
    visible = reachable(disconnected, blank(disconnected))
    isolated = reachable(disconnected, blank(disconnected, (4,)))
    assert (isolated.h - visible.h).nnz == 0
    assert all(a.site[:-1] == b.site[:-1] and a[1:] == b[1:]
               for a, b in zip(visible.states, isolated.states, strict=True))
    left = analyse(disconnected, visible)
    right = analyse(disconnected, isolated)
    assert left == right
    outcomes["isolated_stock"] = {
        "identical_root_statistics": True, "inactive_isolated_site": 4,
        "root_component_exhausted_on_ready_support": not left["support"]["stale_ready"],
        "all_host_stock_exhausted_on_ready_support": False,
        "samples": left["samples"],
    }
    return outcomes


def service_cycle():
    host = path(4)
    ready = mature_on_path(host)
    original = reachable(host, ready)
    assert all(valid_sector(host, s) for s in original.states)
    breached = ready._replace(site=replace(ready.site, 3, UNSEATED))
    damaged = reachable(host, breached)
    assert all(not valid_sector(host, s) for s in damaged.states)
    assert set(original.states).isdisjoint(damaged.states)
    healthy_result = analyse(host, original)
    damaged_result = analyse(host, damaged)

    repair = reachable(host, ready, controls=Controls(audit_site=3))
    blocked = reachable(host, ready, controls=Controls(audit_site=3, restoration_rate=0.))
    assert all(valid_sector(host, s) for s in repair.states)
    result = analyse(host, repair)
    cut = analyse(host, blocked)
    assert result["first_order"]["renewed"] == 12
    assert not cut["support"]["renewed"]
    return {"ordinary_healthy": healthy_result, "external_breach": damaged_result,
            "breach_returns_to_valid_sector": False, "service_with_audit": result, "repair_cut": cut}


def registered_hosts():
    hosts = {f"path_{n}": path(n) for n in (2, 3, 4, 6, 8)}
    hosts.update({
        "triangle": Host(3, ((0, 1), (0, 2), (1, 2))),
        "diamond": Host(4, ((0, 1), (0, 2), (1, 2), (1, 3), (2, 3))),
        "ladder": Host(6, ((0, 1), (0, 3), (1, 2), (1, 4), (2, 5), (3, 4), (4, 5))),
        "binary_host": Host(7, tuple(((i - 1) // 2, i) for i in range(1, 7))),
    })
    return hosts


def run():
    data = {"hosts": {}}
    hosts = registered_hosts()
    for name, host in hosts.items():
        result, sector = nominal(host)
        data["hosts"][name] = result
        print(name, len(sector.states), f'{result["registered_minimum_actuation"]:.8g}', flush=True)
        if name == "path_2":
            data["independent_tensor_oracle"] = tensor_oracle(sector)
    rng = np.random.default_rng(SEED)
    host = hosts["diamond"]
    fixed = Rates.varied(host, rng)
    result, sector = nominal(host, fixed)
    reference = reachable(host, blank(host))
    assert sector.states == reference.states
    assert (sector.h.astype(bool) != reference.h.astype(bool)).nnz == 0
    data["fixed_rate_sensitivity"] = {"seed": SEED, "rates": vars(fixed), "result": result}
    data["controls"] = named_controls()
    data["service_and_breach"] = service_cycle()
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
