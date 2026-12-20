"""Stationary selective-contact assay in a basis with explicit resource sectors."""

from dataclasses import dataclass
from itertools import product
from math import sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply


ARM_PAIRS = (((0, 1), (0, 2)), ((3, 4), (3, 5)))
CLASPS = ((1, 2), (4, 5))
LANES = ((1, 5), (2, 4))
PROFILES = {"edge": (1., 0.), "edge_and_relay": (.60, .16)}
TIMES = np.arange(37) / 2.
WINDOW = (24, 26, 28)
ASSISTED_WINDOW = (28, 30, 32)
HELD_STAGES = 4
VACANT, RESERVED, WRITTEN = range(3)


@dataclass(frozen=True)
class Frame:
    """Physical work position and the locally occupied clasp registers."""

    s: int
    clasps: tuple[int, int]

    @property
    def joined(self):
        return self.s >= 3

    @property
    def pair_mode(self):
        return 0 if not self.joined else 1 if self.s == 3 else 2


@dataclass(frozen=True)
class Law:
    contact: bool = True
    encounter: bool = True
    parking: bool = True
    repair: bool = True
    work_write: bool = True
    native_rate: float = .25
    native_clasp_conduction: float = 1.
    bare_lane: float = .002
    contact_lane: float = .005


class Entries:
    def __init__(self):
        self.rows, self.cols, self.data = [], [], []

    def add(self, i, j, a):
        if a:
            self.rows.append(i)
            self.cols.append(j)
            self.data.append(a)

    def exchange(self, i, j, a=1.):
        self.add(i, j, a)
        self.add(j, i, a)

    def csr(self, size):
        return sparse.coo_matrix((self.data, (self.rows, self.cols)), shape=(size, size)).tocsr()


def max_entry(a):
    return float(np.max(np.abs(a.data), initial=0.))


class Apparatus:
    def __init__(self, *, arms=(True, True), bank=40, readers=20, origin=0, assisted=False):
        self.arms, self.bank, self.readers, self.origin = arms, bank, readers, origin
        self.assisted = assisted
        self.start_mode = -6 if assisted else 0
        self.frames = [Frame(s, clasps) for s in range(self.start_mode, 3) for clasps in product(range(3), repeat=2)]
        self.frames.extend(Frame(s, (0, 0)) for s in range(3, 6 + bank))
        self.index = {f: i for i, f in enumerate(self.frames)}
        self.n_particle = 6 + 2 * readers
        self.joined = np.array([f.joined for f in self.frames])
        self.archived = np.array([f.s >= 6 for f in self.frames])
        self.first_archived = np.array([f.s >= 4 for f in self.frames])
        self.remote_work = np.array([f.s >= 5 for f in self.frames])
        self.source_triangle = np.array([arms[origin] and f.clasps[origin] == WRITTEN for f in self.frames])
        self.source_ports = np.array([3 * origin + 1, 3 * origin + 2])
        self.remote_particle = np.array([j for j in range(self.n_particle) if self.module(j) != origin])
        self.reader = np.array([j for j in range(6, self.n_particle) if self.module(j) == origin], dtype=int)
        self.stock = {f: self.stocks(f) for f in self.frames}
        assert min(q for stocks in self.stock.values() for q in stocks) >= 0

    def module(self, position):
        return position // 3 if position < 6 else (position - 6) // self.readers

    def graph(self, frame, *, written=False):
        edges = [e for m, row in enumerate(ARM_PAIRS) if self.arms[m] for e in row]
        edges.extend(e for j, e in enumerate(CLASPS) if frame.clasps[j] >= (WRITTEN if written else RESERVED))
        if frame.joined:
            edges.extend(LANES)
        return frozenset(edges)

    def stocks(self, frame):
        edges = self.graph(frame)
        return tuple(2 - sum(j in e for e in edges) for j in range(6))

    def clock_hamiltonian(self, law):
        x = Entries()
        write_docks = {-6: (self.origin, VACANT), -5: (self.origin, RESERVED),
                       -3: (1 - self.origin, VACANT), -2: (1 - self.origin, RESERVED)}
        for f, i in self.index.items():
            if f.s < 3:
                for m in range(2):
                    if f.clasps[m] < WRITTEN:
                        target = list(f.clasps)
                        target[m] += 1
                        x.exchange(i, self.index[Frame(f.s, tuple(target))], law.native_rate)
            next_frame = Frame(f.s + 1, f.clasps)
            if f.s in write_docks:
                port, required_phase = write_docks[f.s]
                if law.work_write and f.clasps[port] == required_phase:
                    stages = list(f.clasps)
                    stages[port] += 1
                    x.exchange(i, self.index[Frame(f.s + 1, tuple(stages))])
            elif f.s == 2:
                if law.contact and all(self.arms) and f.clasps == (WRITTEN, WRITTEN):
                    target = Frame(3, (0, 0))
                    assert self.stock[f] == self.stock[target]
                    x.exchange(i, self.index[target])
            elif f.s == 1 and not law.encounter:
                continue
            elif f.s == 6 and not law.parking:
                continue
            elif next_frame in self.index:
                x.exchange(i, self.index[next_frame])
        return x.csr(len(self.frames))

    def hopping(self, f, probe, law):
        a = np.zeros((6, 6))
        for i, j in self.graph(f, written=True) - set(LANES):
            a[i, j] = a[j, i] = law.native_clasp_conduction if (i, j) in CLASPS else 1.
        for i, j in LANES:
            a[i, j] = a[j, i] = law.contact_lane if f.joined else law.bare_lane
        j1, j2 = PROFILES[probe]
        h = np.zeros((self.n_particle,) * 2)
        h[:6, :6] = j1 * a + j2 * (a @ a)
        np.fill_diagonal(h, 0.)
        for module in range(2):
            if self.readers:
                first = 6 + module * self.readers
                for port in (3 * module + 1, 3 * module + 2):
                    h[first, port] = h[port, first] = 1. / sqrt(2.)
                for q in range(first, first + self.readers - 1):
                    h[q, q + 1] = h[q + 1, q] = 1.
        return h

    def hamiltonian(self, law, probe, *, vacuum=False):
        width = HELD_STAGES + (0 if vacuum else self.n_particle)
        x = Entries()
        x.exchange(0, 1)
        if law.repair and self.arms[self.origin]:
            x.exchange(1, 2)
        x.exchange(2, 3)
        if not vacuum:
            x.exchange(3, HELD_STAGES + 3 * self.origin)
        device = x.csr(width)
        local_blocks = []
        for f in self.frames:
            h = device
            if not vacuum:
                particle = sparse.block_diag((np.zeros((HELD_STAGES,) * 2), self.hopping(f, probe, law)),
                                             format="csr")
                h = h + particle
            local_blocks.append(h)
        full = sparse.kron(self.clock_hamiltonian(law), sparse.eye(width), format="csr")
        full += sparse.block_diag(local_blocks, format="csr")
        assert max_entry(full - full.T) < 1.e-13
        return full

    def initial(self, start, *, vacuum=False):
        clasps = {"mature": (WRITTEN, WRITTEN), "stars": (0, 0),
                  "one_clasp": (WRITTEN, 0), "blank": (0, 0)}[start]
        out = np.zeros((len(self.frames), HELD_STAGES + (0 if vacuum else self.n_particle)))
        out[self.index[Frame(self.start_mode, clasps)], 0] = 1.
        return out.ravel()

    def scores(self, trajectory):
        prob = np.abs(trajectory.reshape(len(trajectory), len(self.frames), -1)) ** 2
        particle = prob[:, :, HELD_STAGES:]
        per_frame = prob.sum(axis=2)
        deliver = particle[:, :, self.reader].sum(axis=2)
        caps = np.array([self.graph(f) >= {(0, 1), (3, 4)} for f in self.frames])
        return {
            "joined": per_frame[:, self.joined].sum(axis=1),
            "joined_both_core_bonds": per_frame[:, self.joined & caps].sum(axis=1),
            "archive_both_parity_ready": per_frame[:, self.archived].sum(axis=1),
            "archive_first": per_frame[:, self.first_archived].sum(axis=1),
            "remote_work": per_frame[:, self.remote_work].sum(axis=1),
            "intact_source_triangle": per_frame[:, self.source_triangle].sum(axis=1),
            "source_and_exterior_free_units": per_frame @ np.array([sum(self.stock[f]) for f in self.frames]),
            "inner_reader_delivery": deliver.sum(axis=1),
            "inner_port_delivery": particle[:, :, self.source_ports].sum(axis=(1, 2)),
            "ordinary_exterior_carrier": particle[:, :, self.remote_particle].sum(axis=(1, 2)),
            "audited_recharged": prob[:, :, 3:].sum(axis=(1, 2)),
            "joint_audited_inner_reader_and_parity_ready": deliver[:, self.archived].sum(axis=1),
        }


def evolve(matrix, initial, *, absolute=WINDOW):
    generator = -1j * matrix
    trace = generator.diagonal().sum()
    wave = expm_multiply(generator, initial, start=TIMES[0], stop=TIMES[-1], num=len(TIMES), traceA=trace)
    vector_error = max((np.linalg.norm(wave[i] - expm_multiply(TIMES[i] * generator, initial,
                                                               traceA=TIMES[i] * trace)) for i in absolute), default=0.)
    norm_error = np.max(np.abs(np.sum(np.abs(wave) ** 2, axis=1) - 1.))
    assert max(vector_error, norm_error) < 5.e-10
    return wave, {"absolute_time_vector_error": float(vector_error), "norm_error": float(norm_error)}
