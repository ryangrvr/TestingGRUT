"""Unguided two-particle propagation with a reversible contact record."""

from dataclasses import dataclass
from itertools import combinations
from math import sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply


SITES = tuple(range(6))
PAIRS = tuple(combinations(SITES, 2))
APICES = (0, 3)
APEX = PAIRS.index(APICES)
ARMS = frozenset(((0, 1), (0, 2), (3, 4), (3, 5)))
NATIVE = ARMS | {(1, 2), (4, 5)}
JOINED = (ARMS | {(1, 5), (2, 4)}, ARMS | {(1, 4), (2, 5)})
REGISTERED = 2. * np.pi / 3.
TIME = np.linspace(REGISTERED - .10, REGISTERED + .10, 201)
SENSOR_TIME = np.linspace(REGISTERED + .30, REGISTERED + .50, 201)


def max_abs(a):
    return float(np.max(np.abs(a), initial=0.))


def matter(edges, exchange, weights=None, diagonal=None):
    """Project two ordered hard-core walkers onto the requested statistics."""
    h = np.zeros((len(SITES), len(SITES)), dtype=complex if weights else float)
    weights = {} if weights is None else weights
    for i, j in edges:
        h[j, i] = weights.get((i, j), 1.)
        h[i, j] = h[j, i].conj()
    particle = np.kron(h, np.eye(6)) + np.kron(np.eye(6), h)
    allowed = [6 * i + j for i in SITES for j in SITES if i != j]
    lookup = {n: a for a, n in enumerate(allowed)}
    include = np.zeros((len(allowed), len(PAIRS)))
    for k, (i, j) in enumerate(PAIRS):
        include[lookup[6 * i + j], k] = 1. / sqrt(2.)
        include[lookup[6 * j + i], k] = exchange / sqrt(2.)
    op = include.T @ particle[np.ix_(allowed, allowed)] @ include
    if diagonal is not None:
        op += np.diag(diagonal)
    return op


@dataclass(frozen=True)
class Law:
    g: float
    kappa: float
    addresses: int = 64
    records: bool = False
    sensors: bool = False

    def work(self):
        return 1 + 2 * self.addresses

    def bits(self):
        return 4 if self.records else 1

    def position(self, branch, depth=0):
        return 1 + branch * self.addresses + depth


def item(law, work, pair=APEX, record=0):
    return (work * len(PAIRS) + pair) * law.bits() + record


def start(law, work=0):
    state = np.zeros(law.work() * len(PAIRS) * law.bits())
    state[item(law, work)] = 1.
    return state


def generator(law, exchange):
    d = len(PAIRS) * law.bits()
    parts = [sparse.csr_matrix(np.kron(matter(g, exchange), np.eye(law.bits()))) for g in (NATIVE, *JOINED)]
    h = sparse.block_diag([parts[0]] + [p for p in parts[1:] for _ in range(law.addresses)], format="csr")
    rows, columns, values = [], [], []
    vac = np.arange(d)

    def link(a, b, rate, flip=None):
        if not rate:
            return
        source = a * d + vac
        target = b * d + (vac if flip is None else flip)
        rows.extend((target, source))
        columns.extend((source, target))
        values.extend((np.full(d, rate), np.full(d, rate)))

    flips = {}
    if law.sensors:
        assert law.records and law.addresses >= 36
        for depth, site, bit in ((32, 0, 1), (35, 3, 2)):
            flips[depth] = vac ^ np.repeat([bit if site in x else 0 for x in PAIRS], 4)
    for j in range(2):
        link(0, law.position(j), law.g / sqrt(2.))
        for k in range(1, law.addresses):
            link(law.position(j, k - 1), law.position(j, k), law.kappa, flips.get(k))
    if values:
        extra = sparse.coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))),
                                  shape=h.shape)
        h += extra.tocsr()
    assert max_abs((h - h.T.conj()).data) < 1.e-14
    return h


def mesh(h, initial, samples):
    a = -1j * h
    trace = a.diagonal().sum()
    pre = expm_multiply(samples[0] * a, initial, traceA=samples[0] * trace)
    wave = expm_multiply(a, pre, start=0., stop=samples[-1] - samples[0], num=len(samples), traceA=trace)
    center = len(samples) // 2
    independent = expm_multiply(samples[center] * a, initial, traceA=samples[center] * trace)
    vector_error = float(np.linalg.norm(independent - wave[center]))
    norm_error = max_abs(np.sum(abs(wave) ** 2, axis=1) - 1.)
    assert max(vector_error, norm_error) < 1.e-9
    return wave, {"absolute_time_vector_error": vector_error, "largest_norm_error": norm_error}


def projectors(law):
    w = np.arange(law.work())[:, None, None]
    absolute = np.broadcast_to(w, (law.work(), len(PAIRS), law.bits()))
    p = np.arange(len(PAIRS))[None, :, None]
    joined = absolute > 0
    depth = (absolute - 1) % law.addresses
    out = {
        "joined": joined,
        "joined_and_apices": joined & (p == APEX),
        "away_record": joined & (depth > 0),
        "away_record_and_apices": joined & (depth > 0) & (p == APEX),
        "first_matching": joined & (absolute <= law.addresses),
        "second_matching": absolute > law.addresses,
    }
    if law.records:
        reached = joined & (depth >= 35)
        bits = np.arange(law.bits())[None, None, :]
        out["physical_record_ready"] = reached
        for b in range(4):
            out[f"ready_record_{b:02b}"] = reached & (bits == b)
        out["measured_11_and_actual_apices"] = reached & (bits == 3) & (p == APEX)
        out["ready_and_actual_apices"] = reached & (p == APEX)
    return {k: v.ravel() for k, v in out.items()}


def variation_rates(h, masks):
    coo = h.tocoo()
    bound = {}
    for key, p in masks.items():
        crosses = p[coo.row] != p[coo.col]
        sums = np.bincount(coo.row[crosses], weights=abs(coo.data[crosses]), minlength=h.shape[0])
        # Use an integer upper bound on the commutator norm.
        bound[key] = int(np.ceil(np.max(sums) + 1.e-12))
    return bound


def assay(law, exchange, times):
    h = generator(law, exchange)
    wave, errors = mesh(h, start(law), times)
    weights = abs(wave) ** 2
    masks = projectors(law)
    scores = {name: weights[:, p].sum(axis=1) for name, p in masks.items()}
    matching_error = max_abs(scores["first_matching"] - scores["second_matching"])
    assert matching_error < 5.e-10
    return {"dimension": h.shape[0], "probabilities": {k: v.tolist() for k, v in scores.items()},
            "variation_rates": variation_rates(h, masks), "matching_error": matching_error} | errors
