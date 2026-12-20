"""Independent two-fermion audit of the common-edge square comparison."""

from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from routes import PairSector, accumulated, covariance, max_entry, unordered


REFERENCE = ((0, 1), (2, 3), (2, 3), (0, 1))
EXCHANGE = ((0, 1), (2, 3), (1, 2), (3, 0))
SQUARE = tuple(sorted({unordered(*e) for e in EXCHANGE}))
INPUTS = ((0, 2), (1, 3), (4, 5))
GROUP = {direction: [tuple((direction * j + k) % 4 for j in range(4)) + (4, 5)
                     for k in range(4)] for direction in (1, -1)}


def gates(sector, alpha, beta, perturb=0.):
    out = {}
    opposite = {(0, 2), (1, 3)}
    for e in SQUARE:
        def phase(x, y):
            if x == y:
                return -1. if set(e) <= set(x) else 1.
            if max(x) >= 4:
                return 1.
            forward, reverse = (x, y) if x in opposite else (y, x)
            source, = set(forward) - set(reverse)
            destination, = set(reverse) - set(forward)
            angle = alpha if (destination - source) % 4 == 1 else beta
            if e == (0, 1) and forward == (0, 2):
                angle += perturb
            return np.exp(1j * angle * (1. if x == forward else -1.))
        out[e] = sector.exchange(e, phase)
    return out


def generator(sector, law, receiver):
    n = sector.size
    h = np.zeros((10 * n, 10 * n), dtype=complex)
    rates = [sqrt(k * (6 - k)) for k in range(1, 6)]

    def link(a, b, op):
        x, y = slice(a * n, (a + 1) * n), slice(b * n, (b + 1) * n)
        h[y, x], h[x, y] = op, op.T.conj()

    for route, first in ((REFERENCE, 1), (EXCHANGE, 5)):
        work = 0
        for j, e in enumerate(route):
            scale = rates[j] if j else rates[0] / sqrt(2.)
            target = first + j
            link(work, target, law[unordered(*e)] * scale)
            work = target
        if receiver:
            link(work, 9, sector.eye * rates[-1] / sqrt(2.))
    return h


def case(sector, alpha, beta, perturb):
    law = gates(sector, alpha, beta, perturb)
    rotation = covariance(sector, law, GROUP[1])
    full = max(rotation, covariance(sector, law, GROUP[-1]))
    a, b = [accumulated(law, route)[-1] for route in (REFERENCE, EXCHANGE)]
    assert max_entry(a - sector.eye) < 1.e-13
    active = expm(-.5j * pi * generator(sector, law, True))
    cut = expm(-.5j * pi * generator(sector, law, False))
    out = {}
    for x in INPUTS:
        i = sector.index[x]
        ratio = np.vdot(a[:, i], b[:, i])
        detector = np.sum(abs(active[9 * sector.size:, i]) ** 2)
        w = cut[:, i].reshape(10, sector.size)
        total = np.sum(abs(w[[4, 8]]) ** 2)
        fraction = np.sum(abs(w[4] + w[8]) ** 2) / (2. * total)
        assert abs(fraction - (1. + ratio.real) / 2.) < 1.e-12
        out[str(x)] = {"relative_amplitude": [ratio.real, ratio.imag], "active_detector": float(detector),
                       "passive_fraction": float(fraction),
                       "passive_source_and_ports": np.sum(abs(w[[0, 4, 8]]) ** 2, axis=1).tolist()}
        if x != (4, 5):
            assert detector <= min(1., 2.5 * pi ** 2 * full ** 2) + 1.e-12
            assert fraction <= min(1., full ** 2) + 1.e-12
            assert abs(ratio + 1.) <= 2. * full + 1.e-12
    return {"rotation_error": rotation, "full_square_error": full, "preparations": out}


def square_audit():
    sector = PairSector(6)
    cases = {"square": (.73, .73, 0.), "rotations_complex": (pi / 2., 0., 0.), "rotations_real": (pi, 0., 0.)}
    cases |= {f"imperfect_{x}": (.73, .73, x) for x in (.01, .04, .10)}
    data = {k: case(sector, *v) for k, v in cases.items()}
    errors = []
    for k, q in data.items():
        for x in INPUTS:
            got = q["preparations"][str(x)]
            ref = data["square"]["preparations"][str(x)]
            errors.append(max_entry(np.array(got["passive_source_and_ports"]) - ref["passive_source_and_ports"]))
            if k in ("square", "rotations_real", "rotations_complex"):
                expected = 1. if x == (4, 5) or k == "rotations_complex" else 0.
                assert abs(got["active_detector"] - expected) < 1.e-12
    assert max(errors) < 1.e-12
    return {"cases": data, "largest_passive_population_difference": max(errors)}
