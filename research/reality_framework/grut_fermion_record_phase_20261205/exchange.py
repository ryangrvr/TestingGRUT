"""A stationary work interferometer with physical fermionic mode transport."""

from dataclasses import dataclass
from itertools import combinations
from math import sqrt

import numpy as np


REFERENCE = ((0, 1), (2, 3), (2, 3), (0, 1))
EXCHANGE = ((0, 1), (2, 3), (1, 2), (3, 0))
ROUTES = (REFERENCE, EXCHANGE)
ARMS = ((1, 2, 3, 4), (5, 6, 7, 8))
SOURCE, DETECTOR, WORK_MODES = 0, 9, 10
STAGES = (0, 1, 2, 3, 4, 1, 2, 3, 4, 5)
ORBITS = (0, 1, 2, 3, 4, 5)
PAIRED_RATES = (1.12, .83, 1.05, 1.20, .94)
PAIRED_ENERGIES = (.17, -.12, .23, -.31, .11, .24)


def max_abs(a):
    return float(np.max(np.abs(a), initial=0.))


class Fock:
    def __init__(self, number=2, order=ORBITS):
        self.number = number
        self.order = tuple(order)
        assert sorted(self.order) == list(ORBITS)
        self.rank = {p: i for i, p in enumerate(self.order)}
        self.states = tuple(combinations(ORBITS, number))
        self.index = {x: i for i, x in enumerate(self.states)}
        self.size = len(self.states)
        self.eye = np.eye(self.size)

    def occupancy(self, site):
        return np.diag([site in s for s in self.states]).astype(float)

    def sign_before(self, position, sites):
        return (-1) ** sum(self.rank[x] < self.rank[position] for x in sites)

    def hop(self, start, end):
        """The ordered Fock matrix for c_end^dagger c_start."""
        h = np.zeros((self.size, self.size))
        for column, occupied in enumerate(self.states):
            if start in occupied and end not in occupied:
                remainder = tuple(u for u in occupied if u != start)
                target = tuple(sorted((*remainder, end)))
                h[self.index[target], column] = self.sign_before(start, occupied) * self.sign_before(end, remainder)
        return h

    def swap(self, i, j, *, unsigned=False, block_double=False):
        if unsigned:
            transposition = {i: j, j: i}
            matrix = np.zeros((self.size, self.size))
            for k, occupied in enumerate(self.states):
                out = tuple(sorted(transposition.get(u, u) for u in occupied))
                matrix[self.index[out], k] = 1.
            return matrix
        ni, nj = self.occupancy(i), self.occupancy(j)
        matrix = self.eye - ni - nj + self.hop(i, j) + self.hop(j, i)
        return matrix + ni @ nj if block_double else matrix

    def matter_hopping(self, amplitude):
        h = np.zeros((self.size, self.size))
        for i, j in ((0, 1), (1, 2), (2, 3), (3, 0)):
            h += amplitude * (self.hop(i, j) + self.hop(j, i))
        return h

    def state(self, occupied):
        vector = np.zeros(self.size)
        vector[self.index[tuple(sorted(occupied))]] = 1.
        return vector


@dataclass(frozen=True)
class Law:
    receiver: bool = True
    unsigned: bool = False
    block_double: bool = False
    additional_phase: bool = False
    paired_change: bool = False
    bare_hop: float = 0.

    def rates(self):
        weights = np.array([sqrt(k * (6 - k)) for k in range(1, 6)])
        return weights * PAIRED_RATES if self.paired_change else weights

    def energies(self):
        return PAIRED_ENERGIES if self.paired_change else (0.,) * 6


def edge_gate(fock, law, arm, step):
    i, j = ROUTES[arm][step]
    gate = fock.swap(i, j, unsigned=law.unsigned, block_double=law.block_double)
    if law.additional_phase and arm == 1 and step == 0:
        spectator = fock.occupancy(2) @ (fock.occupancy(0) + fock.occupancy(1))
        phase = np.diag((-1.) ** np.diag(spectator))
        assert max_abs(phase @ gate - gate @ phase) == 0.
        gate = phase @ gate
    return gate


def indices(work, matter_size):
    return slice(work * matter_size, (work + 1) * matter_size)


def hamiltonian(fock, law):
    rates, energy = law.rates(), law.energies()
    h = np.kron(np.diag([energy[k] for k in STAGES]), fock.eye)
    h += np.kron(np.eye(WORK_MODES), fock.matter_hopping(law.bare_hop))

    def add(source, target, operator, scale):
        a, b = indices(source, fock.size), indices(target, fock.size)
        h[b, a] += scale * operator
        h[a, b] += scale * operator.T.conj()

    for arm, addresses in enumerate(ARMS):
        previous = SOURCE
        for step, address in enumerate(addresses):
            scale = rates[step] / sqrt(2.) if step == 0 else rates[step]
            add(previous, address, edge_gate(fock, law, arm, step), scale)
            previous = address
        if law.receiver:
            add(previous, DETECTOR, fock.eye, rates[-1] / sqrt(2.))
    assert max_abs(h - h.T.conj()) < 1.e-14
    return h


def branch_maps(fock, law):
    """Extract accumulated matter transport at each address."""
    maps = [fock.eye for _ in range(WORK_MODES)]
    for arm, addresses in enumerate(ARMS):
        accumulated = fock.eye
        for step, address in enumerate(addresses):
            accumulated = edge_gate(fock, law, arm, step) @ accumulated
            maps[address] = accumulated
    return maps


def clock_only(law):
    weights, energy = law.rates(), law.energies()
    h = np.diag([energy[x] for x in STAGES])
    for arm in ARMS:
        for k, (a, b) in enumerate(zip((SOURCE, *arm[:-1]), arm, strict=True)):
            h[a, b] = h[b, a] = weights[k] / sqrt(2.) if k == 0 else weights[k]
        if law.receiver:
            h[arm[-1], DETECTOR] = h[DETECTOR, arm[-1]] = weights[-1] / sqrt(2.)
    return h


def inclusion(fock, law, occupied, detector):
    """Physical image of the paired work stages for the specified matter input."""
    maps = branch_maps(fock, law)
    matter = fock.state(occupied)
    out = np.zeros((WORK_MODES * fock.size, 6 if detector else 5))
    out[indices(SOURCE, fock.size), 0] = matter
    for k in range(4):
        for arm in ARMS:
            address = arm[k]
            out[indices(address, fock.size), k + 1] = maps[address] @ matter / sqrt(2.)
    if detector:
        out[indices(DETECTOR, fock.size), 5] = maps[ARMS[0][-1]] @ matter
    return out
