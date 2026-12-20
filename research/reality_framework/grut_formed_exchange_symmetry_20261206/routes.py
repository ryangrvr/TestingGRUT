"""Fermion exchange and return routes defined on occupied contact support."""

from itertools import combinations, permutations

import numpy as np


def unordered(i, j):
    return tuple(sorted((i, j)))


def edge_image(edges, p):
    return frozenset(unordered(p[i], p[j]) for i, j in edges)


def max_entry(a):
    return float(np.max(np.abs(a), initial=0.))


class PairSector:
    """Ordered two-fermion sector in a physical orbital basis."""

    def __init__(self, orbitals):
        self.orbitals = orbitals
        self.states = list(combinations(range(orbitals), 2))
        self.index = {x: i for i, x in enumerate(self.states)}
        self.size = len(self.states)
        self.eye = np.eye(self.size, dtype=complex)

    def state(self, x):
        return self.eye[:, self.index[tuple(sorted(x))]]

    def lift(self, p):
        result = np.zeros((self.size, self.size), dtype=complex)
        for k, (a, b) in enumerate(self.states):
            i, j = p[a], p[b]
            result[self.index[unordered(i, j)], k] = 1. if i < j else -1.
        return result

    def exchange(self, edge, phase):
        a, b = edge
        p = list(range(self.orbitals))
        p[a], p[b] = b, a
        factors = [phase(x, unordered(*map(p.__getitem__, x))) for x in self.states]
        g = self.lift(p) * np.array(factors)
        assert max(max_entry(g - g.T.conj()), max_entry(g @ g - self.eye)) < 1.e-13
        return g


def accumulated(gates, route):
    state = np.eye(next(iter(gates.values())).shape[0], dtype=complex)
    out = []
    for e in route:
        state = gates[unordered(*e)] @ state
        out.append(state)
    return out


def covariance(sector, gates, group):
    error = 0.
    for p in group:
        u = sector.lift(p)
        for (i, j), g in gates.items():
            error = max(error, float(np.linalg.norm(u @ g @ u.T.conj() - gates[unordered(p[i], p[j])], ord=2)))
    return error


def neighbours(edges, a):
    return set(j if i == a else i for i, j in edges if a in (i, j))


def derive_frame(edges, a, b, incoming=None):
    """Find the two return histories using the actual matched clasp ports."""
    left, right = neighbours(edges, a), neighbours(edges, b)
    assert len(left) == len(right) == 2 and left.isdisjoint(right)
    assert {a, b}.isdisjoint(left | right)
    u = min(left) if incoming is None else incoming
    assert u in left
    v, = left - {u}
    links = {x: neighbours(edges, x) & right for x in left}
    if any(len(y) != 1 for y in links.values()):
        raise ValueError("Two cross clasps are required for the port reflection")
    left_partner = {x: next(iter(y)) for x, y in links.items()}
    w = left_partner[v]
    assert len(set(left_partner.values())) == 2 and unordered(w, v) in edges
    reflected = list(range(8))
    reflected[u], reflected[v] = v, u
    reflected[left_partner[u]], reflected[w] = w, left_partner[u]
    p = tuple(reflected)
    assert edge_image(edges, p) == edges
    half = ((a, u), (b, w), (w, v))
    mirror = tuple((p[i], p[j]) for i, j in half)
    routes = (half + half[::-1], half + mirror[::-1])
    assert all(unordered(i, j) in edges for route in routes for i, j in route)
    return {"reflection": p, "incoming": u, "midpoint": unordered(u, v), "half": half,
            "mirrored_half": mirror, "routes": routes}


def formed_gates(sector, edges, a, b, incoming, *, spectator=True, breaker=False, transport=True):
    two_steps = {p for p in combinations(range(6), 2)
                 if p not in edges and neighbours(edges, p[0]) & neighbours(edges, p[1])}
    result = {}
    for e in sorted(edges):
        if not transport:
            result[e] = sector.eye
            continue
        theta = (.73 if a in e else -.29 if b in e else .41) if spectator else 0.

        def phase(x, y):
            extra = -1. if breaker and e == unordered(a, incoming) and b in x and set(e) & set(x) else 1.
            return extra * np.exp(1j * theta * (int(y in two_steps) - int(x in two_steps)))

        result[e] = sector.exchange(e, phase)
    return result


def graph_stabilizers(arms, native, joined):
    """Automorphisms preserving physically identified roles and graph stages."""
    anchored, equivalent, final_unmarked = [], [], []
    for p in permutations(range(6)):
        if edge_image(joined, p) != joined:
            continue
        final_unmarked.append(p)
        if {p[0], p[3]} != {0, 3} or edge_image(arms, p) != arms or edge_image(native, p) != native:
            continue
        equivalent.append(p)
        if p[0] == 0 and p[3] == 3:
            anchored.append(p)
    return {"joined_unmarked": final_unmarked, "preserving_both_stages": equivalent, "marked_apices": anchored}
