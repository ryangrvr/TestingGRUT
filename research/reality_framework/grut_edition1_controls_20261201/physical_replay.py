"""Dense checks of a chain-memory bound and finite mediator comparisons."""

from itertools import product
import json
from math import pi, sqrt
import platform

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.linalg import expm


I = np.eye(2)
X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])
Z = np.diag([1., -1.])


def kron(*ops):
    out = np.ones((1, 1))
    for op in ops:
        out = np.kron(out, op)
    return out


def spin(mode, index, length):
    return kron(*(mode if site == index else I for site in range(length)))


def comm(a, b):
    return a @ b - b @ a


def norm(a):
    return float(np.linalg.norm(a, ord=2))


def normalization(m, r):
    return sqrt((1 - r**2) / (1 - r**(2 * m)))


def end_mode(m, r):
    return normalization(m, r) * sum(
        r**j * kron(*([X] * j), Z, *([I] * (m - j - 1))) for j in range(m)
    )


def chain_check(m, length, rng):
    k, h = 1, .5
    r = h / k
    gam = end_mode(m, r)
    local = end_mode(length, r)
    parity = kron(*([X] * m))
    local_parity = kron(*([X] * length))
    tail_dim = np.eye(2**(m - length))
    a = normalization(m, r) / normalization(length, r)
    b = r**length * normalization(m, r) / normalization(m - length, r)
    q = 2**(length + 1)
    arbitrary = rng.normal(size=(q, q)) + 1j * rng.normal(size=(q, q))
    arbitrary = arbitrary + arbitrary.T.conj()
    arbitrary *= .4 / norm(arbitrary)
    reader = .4 * kron(local, X)
    head_dim = 2**length
    tip_dim = 2**(m - length)
    reordered_mode = kron(gam, I).reshape(head_dim, tip_dim, 2, head_dim, tip_dim, 2)
    reordered_mode = reordered_mode.transpose(0, 2, 1, 3, 5, 4).reshape(2**(m+1), -1)
    predicted = []
    measured = []
    for term in (arbitrary, reader):
        first = comm(term, kron(local, I))
        second = comm(term, kron(local_parity, I))
        predicted.append(max(norm(a * first + b * second), norm(a * first - b * second)))
        measured.append(norm(comm(kron(term, tail_dim), reordered_mode)))
    assert np.max(np.abs(np.array(predicted) - measured)) < 1e-11
    assert abs(a*a + b*b - 1) < 1e-12
    assert abs(measured[1] - .8*b) < 1e-11

    chain = -k * sum(spin(Z, j, m) @ spin(Z, j + 1, m) for j in range(m - 1))
    chain -= h * sum(spin(X, j, m) for j in range(m))
    bare = 2 * k * normalization(m, r) * r**m
    assert abs(norm(comm(chain, gam)) - bare) < 1e-11
    # The commutator test orders the apparatus before the tail. The evolution orders it last.
    full = kron(chain, I) + .4 * kron(local, tail_dim, X)
    initial = np.eye(2**m)[0]
    plus = initial + gam @ initial
    plus /= np.linalg.norm(plus)
    minus = parity @ plus
    assert np.linalg.norm(gam @ plus - plus) < 1e-12
    assert np.linalg.norm(gam @ minus + minus) < 1e-12
    u = expm(-1j * full)
    full_states = [(u @ kron(p, np.array([1., 0.])).ravel()).reshape(-1, 2) for p in (plus, minus)]
    rho0, rho1 = [p.T @ p.conj() for p in full_states]
    contrast = float(np.abs(np.linalg.eigvalsh(rho0 - rho1)).sum() / 2)
    parity_bound = norm(comm(reader, kron(local_parity, I)))
    full_comm = norm(comm(full, kron(gam, I)))
    assert contrast <= parity_bound + 1e-11
    assert full_comm + bare + 1e-11 >= b * contrast
    return {"M": m, "support": length, "tail_coefficient": b,
            "arbitrary_norm": measured[0], "local_reader_norm": measured[1],
            "bare_norm": bare, "full_reader_norm": full_comm,
            "matched_pointer_contrast_t1": contrast, "parity_influence_upper_t1": parity_bound,
            "bare_mode_certificate_norm_lower_from_contrast_t1": max(0., b*contrast - bare)}


def ppt_min(z, energies, amplitudes, covariance, t):
    delta = z[:, None, :] - z[None, :, :]
    damping = (t / 4) * np.einsum("abi,ij,abj->ab", delta, covariance, delta)
    phase = -1j * t * (energies[:, None] - energies[None, :])
    state = amplitudes[:, None] * amplitudes.conj()[None, :] * np.exp(-damping + phase)
    n = len(amplitudes) // 2
    partial = state.reshape(2, n, 2, n).transpose(2, 1, 0, 3).reshape(2*n, 2*n)
    return float(np.linalg.eigvalsh(partial)[0])


def ppt_controls():
    pair = np.array(list(product((1., -1.), repeat=2)))
    gamma = 3 * I
    recovered = gamma - gamma @ np.linalg.solve(gamma + 1.5 * I, gamma)
    covariances = [gamma, np.array([[3., 2.7], [2.7, 3.]]), recovered]
    pair_values = [ppt_min(pair, np.prod(pair, axis=1), np.full(4, .5), cov, .2)
                   for cov in covariances]
    assert np.max(np.abs(np.array(pair_values) - [.067842788, -.018696666, -.076994398])) < 5e-10

    trios = np.array(list(product((1., -1.), repeat=3)))
    energies = trios[:, 0] * (trios[:, 1] + trios[:, 2])
    ghz_amplitudes = .5 * (trios[:, 1] == trios[:, 2])
    collective = ppt_min(trios, energies, ghz_amplitudes, 2.5 * np.eye(3), .12)
    assert abs(collective - (-.006491978)) < 5e-10
    star_eigenvalues = np.linalg.eigvalsh(
        2.5 * np.eye(3) + np.array([[0, 2j, 2j], [-2j, 0, 0], [-2j, 0, 0]])
    )
    assert np.allclose(star_eigenvalues, [2.5 - 2*sqrt(2), 2.5, 2.5 + 2*sqrt(2)],
                       rtol=0, atol=1e-12)
    return {"two_mass_min_PPT": pair_values, "three_mass_min_PPT": collective,
            "three_mass_cut_generator_spectrum": star_eigenvalues.tolist()}


def gaussian_loops():
    a, b = .7, 1.3
    # Coefficients of Q and P. Their vacuum standard deviations are 1/sqrt(2).
    rect_a = np.array([0., a, a, 0., 0.])
    rect_b = np.array([0., 0., b, b, 0.])
    rectangle_phase = float(np.dot(rect_a[:-1], np.diff(rect_b)))
    rectangle_budget = (np.abs(np.diff(rect_a)).sum() * np.abs(np.diff(rect_b)).sum()) / 4
    assert abs(rectangle_phase - rectangle_budget) < 1e-10
    assert abs(rectangle_phase - a*b) < 1e-10

    smooth_phase = quad(lambda t: a*b*np.sin(t)**2, 0, 2*pi, epsabs=1e-12)[0]
    b_a = quad(lambda t: abs(a*np.cos(t))/sqrt(2), 0, 2*pi, epsabs=1e-12)[0]
    b_b = quad(lambda t: abs(b*np.sin(t))/sqrt(2), 0, 2*pi, epsabs=1e-12)[0]
    assert abs(smooth_phase - pi*a*b) < 1e-10
    assert abs(b_a*b_b/2 - 4*a*b) < 1e-10
    return {"rectangle_phase": rectangle_phase, "rectangle_bound": float(rectangle_budget),
            "smooth_phase": smooth_phase, "smooth_bound": b_a*b_b/2}


def qubit_bus():
    a = pi / 4
    _, vectors = np.linalg.eigh((X - Y + Z) / sqrt(3))
    initial = vectors[:, 1]
    budget = np.zeros(2)
    states = {(x, y): initial.copy() for x, y in product((0, 1), repeat=2)}
    for arm, sign, pauli in ((1, -1, Y), (0, -1, X), (1, 1, Y), (0, 1, X)):
        unitary = expm(-1j * sign * a * pauli)
        variances = []
        for bits, state in states.items():
            if bits[arm]:
                mean = np.vdot(state, pauli @ state).real
                variances.append(1 - mean**2)
                states[bits] = unitary @ state
        budget[arm] += a * sqrt(max(variances))
    amplitudes = {bits: np.vdot(initial, state) for bits, state in states.items()}
    assert max(abs(1 - abs(amp)) for amp in amplitudes.values()) < 1e-10
    product_phase = amplitudes[1, 1]*amplitudes[0, 0] / (amplitudes[1, 0]*amplitudes[0, 1])
    phase = abs(float(np.angle(product_phase)))
    assert abs(phase - pi/3) < 1e-10
    assert np.allclose(budget, pi/sqrt(6), rtol=0, atol=1e-10)
    return {"controlled_phase_abs": phase, "conditional_uncertainty_budgets": budget.tolist(),
            "linear_bound_same_budget": float(np.prod(budget) / 2)}


def main():
    rng = np.random.default_rng(70241)
    return {
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "scipy": scipy.__version__},
        "seed": 70241,
        "memory": [chain_check(m, length, rng) for m, length in ((4, 1), (6, 2), (6, 4))],
        "collective_and_correlated_noise": ppt_controls(),
        "gaussian": gaussian_loops(),
        "qubit_bus": qubit_bus(),
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
