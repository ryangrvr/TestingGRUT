"""Bounded local motion and collision-generated dock access."""

from dataclasses import dataclass
from itertools import combinations
from math import pi, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply


G = 1.
DELTA = 10.
GAMMA = G ** 2 / DELTA
WORK_HOP = 1.
PEER_HOP = .5
BOUND_HOP = .5


def time_prescription(size):
    return pi * sqrt(size) * sqrt(1. + (G / DELTA) ** 2) / (2. * G)


def max_entry(matrix):
    return float(np.max(np.abs(matrix.data), initial=0.))


class LaplacianEntries:
    def __init__(self, dimension):
        self.size = dimension
        self.diagonal = np.zeros(dimension)
        self.rows, self.columns, self.values = [], [], []

    def move(self, i, j, rate):
        if rate:
            self.diagonal[[i, j]] += rate
            self.couple(i, j, -rate)

    def couple(self, i, j, amplitude):
        self.rows.extend((i, j))
        self.columns.extend((j, i))
        self.values.extend((amplitude, amplitude))

    def finish(self):
        off_diagonal = sparse.coo_matrix((self.values, (self.rows, self.columns)),
                                        shape=(self.size, self.size)).tocsr()
        return off_diagonal + sparse.diags(self.diagonal, format="csr")


def evolve(h, initial, time):
    evolution = (-1j * time) * h
    return expm_multiply(evolution, initial, traceA=evolution.diagonal().sum())


def evolve_mesh(h, initial, time, steps=129):
    evolution = -1j * h
    return expm_multiply(evolution, initial, start=0., stop=time, num=steps, traceA=evolution.diagonal().sum())


@dataclass
class LineEncounters:
    length: int
    peers: int
    mobile: bool = True

    def __post_init__(self):
        n, m = self.length, self.peers
        self.positions = list(combinations(range(n), m))
        lookup = {x: i for i, x in enumerate(self.positions)}
        count = len(self.positions)
        self.free_size = count * n
        self.size = count * (n + m)
        self.docks = [np.arange(self.free_size + j * count, self.free_size + (j + 1) * count) for j in range(m)]
        self.entry = [np.fromiter((i * n + x[j] for i, x in enumerate(self.positions)), dtype=int) for j in range(m)]
        self.access = [np.concatenate((x, y)) for x, y in zip(self.entry, self.docks, strict=True)]
        flat = np.concatenate(self.access)
        assert len(flat) == len(set(flat))

        kinetic = LaplacianEntries(self.size)
        for q, x in enumerate(self.positions):
            for work in range(n - 1):
                i = q * n + work
                kinetic.move(i, i + 1, WORK_HOP)
            if not self.mobile:
                continue
            for j, site in enumerate(x):
                new_site = site + 1
                if new_site >= n or new_site in x:
                    continue
                new_q = lookup[x[:j] + (new_site,) + x[j + 1:]]
                for work in range(n):
                    kinetic.move(q * n + work, new_q * n + work, PEER_HOP)
                for dock in range(m):
                    kinetic.move(self.docks[dock][q], self.docks[dock][new_q],
                                 BOUND_HOP if dock == j else PEER_HOP)
        self.kinetic = kinetic.finish()
        self.collision_diagonal = np.zeros(self.size)
        self.dock_diagonal = np.zeros(self.size)
        tunnel = LaplacianEntries(self.size)
        for source, target in zip(self.entry, self.docks, strict=True):
            self.collision_diagonal[source] = GAMMA
            self.dock_diagonal[target] = DELTA
            for i, j in zip(source, target, strict=True):
                tunnel.couple(i, j, G)
        self.tunnel = tunnel.finish()
        self.separated = lookup[tuple(range(n - m, n))] * n
        assert max_entry(self.kinetic - self.kinetic.T) == 0.
        assert np.linalg.norm(self.kinetic @ np.ones(self.size), ord=np.inf) < 1.e-14

    def hamiltonian(self, *, compensated, mark=None):
        diagonal = self.dock_diagonal.copy()
        if mark is not None:
            diagonal[self.docks[mark]] = 0.
        # A spring contributes its diagonal and tunneling as one physical term.
        if compensated:
            diagonal += self.collision_diagonal
        return self.kinetic + self.tunnel + sparse.diags(diagonal, format="csr")

    def starts(self):
        x = np.zeros((self.size, 2))
        x[:self.free_size, 0] = 1. / sqrt(self.free_size)
        x[self.separated, 1] = 1.
        return x

    def null_error(self):
        state = np.ones(self.size)
        state[self.free_size:] = -G / DELTA
        state /= np.linalg.norm(state)
        protected = self.hamiltonian(compensated=True)
        error = float(np.linalg.norm(protected @ state))
        assert error < 1.e-12
        return error


def relative_ring(length, *, compensated, marked):
    matrix = LaplacianEntries(length + 1)
    for site in range(length):
        matrix.move(site, (site + 1) % length, WORK_HOP + PEER_HOP)
    matrix.couple(0, length, G)
    matrix.diagonal[0] += GAMMA if compensated else 0.
    matrix.diagonal[length] += 0. if marked else DELTA
    return matrix.finish()


def labelled_ring(length, *, compensated, marked):
    free = length * length
    all_modes = free + length
    entries = LaplacianEntries(all_modes)
    for x in range(length):
        for y in range(length):
            i = x * length + y
            entries.move(i, ((x + 1) % length) * length + y, WORK_HOP)
            entries.move(i, x * length + (y + 1) % length, PEER_HOP)
            if x == y:
                entries.couple(i, free + x, G)
                entries.diagonal[i] += GAMMA if compensated else 0.
        entries.move(free + x, free + (x + 1) % length, BOUND_HOP)
        entries.diagonal[free + x] += 0. if marked else DELTA
    columns = [(x - y) % length for x in range(length) for y in range(length)] + [length] * length
    include = sparse.coo_matrix((np.full(all_modes, 1. / sqrt(length)), (np.arange(all_modes), columns)),
                                shape=(all_modes, length + 1)).tocsr()
    return entries.finish(), include
