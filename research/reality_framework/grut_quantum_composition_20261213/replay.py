"""Replay the finite preparation bound and the correlated real comparison."""

import argparse
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.linalg import expm


I = np.eye(2)
X = np.array([[0, 1], [1, 0]], dtype=float)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0])
YY = np.kron(Y, Y).real
PHI = np.array([1.0, 0.0, 0.0, 1.0]) / math.sqrt(2)
B_COMPLEX = 6 * math.sqrt(2)
# The published separable-source bound is displayed as 7.66.
B_REAL = 7.67
PUBLISHED_SCORE = 8.09
LOWER_SCORE = 8.06


def kron(*operators):
    result = operators[0]
    for next_operator in operators[1:]:
        result = np.kron(result, next_operator)
    return result


def project(vector):
    return np.outer(vector, vector.conj())


def noisy_pair(visibility):
    return visibility * project(PHI) + (1 - visibility) * np.eye(4) / 4


def charlie_settings(x_axis, y_axis, z_axis):
    return [
        (z_axis + x_axis) / math.sqrt(2),
        (z_axis - x_axis) / math.sqrt(2),
        (z_axis + y_axis) / math.sqrt(2),
        (z_axis - y_axis) / math.sqrt(2),
        (x_axis + y_axis) / math.sqrt(2),
        (x_axis - y_axis) / math.sqrt(2),
    ]


def score_operators():
    """Return the three CHSH pairs for each fixed Bob outcome."""
    for b1, b2 in itertools.product(range(2), repeat=2):
        yield (
            ((0, 0, 1, (-1)**b2), (1, 0, 1, (-1)**b1)),
            ((0, 2, 3, (-1)**b2), (2, 2, 3, -(-1)**(b1 + b2))),
            ((1, 4, 5, (-1)**b1), (2, 4, 5, -(-1)**(b1 + b2))),
        )


def probabilities(reference=None, visibilities=(1.0, 1.0)):
    """P(a,b,c|x,z) from Born effects, with no reference at Bob."""
    signal = kron(*(noisy_pair(v) for v in visibilities))
    if reference is None:
        alice = [Z, X, Y]
        charlie = charlie_settings(X, Y, Z)
        identity = I
    else:
        alice = [kron(Z, I), kron(X, I), YY]
        charlie = charlie_settings(kron(X, I), YY, kron(Z, I))
        identity = np.eye(4)
        # Regroup A,B1,B2,C,rA,rC as (A,rA),(B1,B2),(C,rC).
        order = (0, 4, 1, 2, 3, 5)
        signal = kron(signal, reference).reshape((2,) * 12)
        signal = signal.transpose(order + tuple(6 + idx for idx in order)).reshape(64, 64)

    result = np.empty((3, 6, 4, 2, 2))
    for b, (b1, b2) in enumerate(itertools.product(range(2), repeat=2)):
        bell = kron(I, np.linalg.matrix_power(X, b2) @ np.linalg.matrix_power(Z, b1)) @ PHI
        bob = project(bell)
        for x, z, a, c in itertools.product(range(3), range(6), range(2), range(2)):
            alice_effect = (identity + (-1)**a * alice[x]) / 2
            charlie_effect = (identity + (-1)**c * charlie[z]) / 2
            operator = kron(alice_effect, bob, charlie_effect)
            result[x, z, b, a, c] = np.einsum("ij,ji->", operator, signal).real
    assert np.max(np.abs(result.sum(axis=(2, 3, 4)) - 1)) < 3e-14
    assert result.min() > -3e-14
    return result


def bell_components(probs):
    correlators = np.einsum("xzbac,a,c->xzb", probs, [1, -1], [1, -1])
    values = np.zeros(3)
    for b, components in enumerate(score_operators()):
        for component, ((x, z, z_alt, sign), (x_other, _, _, sign_other)) in enumerate(components):
            values[component] += (
                sign * (correlators[x, z, b] + correlators[x, z_alt, b])
                + sign_other * (correlators[x_other, z, b] - correlators[x_other, z_alt, b])
            )
    return values


def two_rebit_cap(bob_probabilities):
    probabilities = np.asarray(bob_probabilities)
    assert (probabilities >= 0).all() and np.isclose(probabilities.sum(), 1)
    return min(B_COMPLEX, max(2 + 4 * math.sqrt(2), math.sqrt(192 * (probabilities @ probabilities))))


def check_two_rebit_bound():
    """Compare the analytic upper bound to arbitrary fixed real detector effects."""
    rng = np.random.default_rng(70701)
    max_gap = -math.inf
    for _ in range(300):
        bob = rng.dirichlet(np.ones(4))
        axes = rng.uniform(0, 2 * math.pi, 9)
        observables = np.cos(axes)[:, None, None] * Z + np.sin(axes)[:, None, None] * X
        for index, operator in enumerate(observables):
            if rng.random() < 0.2:
                observables[index] = rng.choice((-1, 1)) * I
            else:
                amplitude = rng.uniform(0.8, 1)
                observables[index] = amplitude * operator + (1 - amplitude) * I
        alice, charlie = observables[:3], observables[3:]
        probs = np.zeros((3, 6, 4, 2, 2))
        for b in range(4):
            entries = rng.normal(size=(4, 4))
            state = entries @ entries.T
            state *= bob[b] / np.trace(state)
            for x, z, a, c in itertools.product(range(3), range(6), range(2), range(2)):
                operator = kron((I + (-1)**a * alice[x]) / 2, (I + (-1)**c * charlie[z]) / 2)
                probs[x, z, b, a, c] = np.trace(operator @ state)
        score = bell_components(probs).sum()
        max_gap = max(max_gap, score - two_rebit_cap(bob))
    assert max_gap <= 3e-14
    return {
        "traceless_uniform_cap": 4 * math.sqrt(3),
        "uniform_cap": two_rebit_cap([0.25] * 4),
        "cap_for_each_bob_probability_at_most_0_30": two_rebit_cap([0.3, 0.3, 0.3, 0.1]),
        "cap_for_each_bob_probability_at_most_one_third": two_rebit_cap([1 / 3] * 3 + [0]),
        "minimum_probability_collision_for_reported_score_floor": LOWER_SCORE**2 / 192,
        "shared_classical_label_can_beat_uniform_cap": 3 * (1 + math.sqrt(3)),
        "random_instances": 300,
        "maximum_score_minus_cap_in_random_instances": max_gap,
    }


def endpoint_state(state, distance):
    reshaped = state.reshape(2, 2 ** (distance - 1), 2)
    endpoints = reshaped.transpose(0, 2, 1).reshape(4, -1)
    return endpoints @ endpoints.T


def rotate(state, distance, left, right, left_pattern, right_pattern, angle):
    """A real rotation in a two-site plane. Bit order follows the supplied sites."""
    indices = np.arange(state.size)
    left_mask = 1 << (distance - left)
    right_mask = 1 << (distance - right)
    mask = left_mask | right_mask
    basis = indices[(indices & mask) == 0]
    p = basis | (left_pattern[0] * left_mask) | (left_pattern[1] * right_mask)
    q = basis | (right_pattern[0] * left_mask) | (right_pattern[1] * right_mask)
    old_p = state[p].copy()
    old_q = state[q].copy()
    state[p] = math.cos(angle) * old_p - math.sin(angle) * old_q
    state[q] = math.sin(angle) * old_p + math.cos(angle) * old_q


def prepare_reference(distance):
    """Entangle the middle, then move the two rebits outward by disjoint rotations."""
    left = (distance - 1) // 2
    right = left + 1
    state = np.zeros(2 ** (distance + 1))
    state[0] = 1
    rotate(state, distance, left, right, (0, 0), (1, 1), -math.pi / 4)
    history = [endpoint_state(state, distance)]
    while left > 0 or right < distance:
        if left > 0:
            rotate(state, distance, left, left - 1, (1, 0), (0, 1), math.pi / 2)
            left -= 1
        if right < distance:
            rotate(state, distance, right, right + 1, (1, 0), (0, 1), math.pi / 2)
            right += 1
        history.append(endpoint_state(state, distance))
    return history


def path_matchings(edge, distance):
    if edge >= distance:
        yield ()
        return
    yield from path_matchings(edge + 1, distance)
    for rest in path_matchings(edge + 2, distance):
        yield (3 << edge,) + rest


def exhaust_causal_cones(distance):
    """Search all path-matching light cones, independently of gate entries."""
    matchings = tuple(path_matchings(0, distance))
    reach = {(1, 1 << distance)}
    for depth in range(1, distance + 1):
        next_reach = set()
        for a_mask, c_mask in reach:
            for matching in matchings:
                a_new, c_new = a_mask, c_mask
                for edge in matching:
                    if edge & a_mask:
                        a_new |= edge
                    if edge & c_mask:
                        c_new |= edge
                if a_new & c_new:
                    return depth
                next_reach.add((a_new, c_new))
        reach = next_reach
    raise AssertionError("Path light cones did not meet")


def cut_bound(distance, jt, terms=80):
    """Upper bound as an exact rational, including the positive series remainder."""
    if distance < 3:
        raise ValueError("The cut endpoints must be interior")
    a = 2 * Fraction(jt)
    if terms + 3 <= 3 * a:
        raise ValueError("Increase terms for the geometric remainder estimate")
    total = Fraction(0)
    for length in ((distance - 1) // 2, distance // 2):
        walks = [1] + [0] * (length - 1)
        weight = a * a / 2
        for n in range(1, terms + 1):
            total += walks[-1] * weight / 2
            walks = [l + c + r for l, c, r in zip([0] + walks, walks, walks[1:] + [0])]
            weight *= a / (n + 2)

    # For n >= terms+1 each of the two walks is bounded by 3**(n-1).
    # The first omitted term for both walks is at most 3**terms * weight.
    remainder = 3**terms * weight / (1 - 3 * a / (terms + 3))
    return total + remainder


def trace_distance(rho, sigma):
    return float(np.abs(np.linalg.eigvalsh(rho - sigma)).sum() / 2)


def test_continuous_dynamics():
    """Check genuinely overlapping real generators against cut evolution."""
    rng = np.random.default_rng(387905)
    rows = []
    for distance in range(3, 7):
        cut = (distance - 1) // 2
        dim = 2 ** (distance + 1)
        terms = []
        for site in range(distance):
            raw = rng.normal(size=(4, 4))
            skew = raw - raw.T
            skew /= np.linalg.norm(skew, 2)
            terms.append(kron(np.eye(2**site), skew, np.eye(2**(distance - site - 1))))
        generator = np.sum(terms, axis=0)
        seed = np.eye(dim)[:, 0]
        for duration in (Fraction(1, 10), Fraction(1, 4), Fraction(1, 2)):
            evolution = expm(float(duration) * generator)
            cut_evolution = expm(float(duration) * (generator - terms[cut]))
            lhs = endpoint_state(evolution @ seed, distance)
            rhs = endpoint_state(cut_evolution @ seed, distance)
            gap = trace_distance(lhs, rhs)
            bound = float(cut_bound(distance, duration))
            cut_product = kron(
                np.trace(rhs.reshape(2, 2, 2, 2), axis1=1, axis2=3),
                np.trace(rhs.reshape(2, 2, 2, 2), axis1=0, axis2=2),
            )
            assert gap <= bound + 3e-14
            assert trace_distance(rhs, cut_product) < 3e-14
            rows.append([distance, float(duration), gap, bound])
    return rows


def direct_gibbs_reference(distance, beta_j):
    """Sum over all Y-eigenvalue spin assignments for a finite open chain."""
    labels = np.arange(2 ** (distance + 1), dtype=np.int64)
    spins = 1 - 2 * ((labels[:, None] >> np.arange(distance + 1)) & 1)
    weights = np.exp(beta_j * (spins[:, :-1] * spins[:, 1:]).sum(axis=1))
    return float(weights @ (spins[:, 0] * spins[:, -1]) / weights.sum())


def run():
    ideal = probabilities()
    score = float(bell_components(ideal).sum())
    assert abs(score - B_COMPLEX) < 2e-14

    circuit = []
    pure_reference = project(np.array([1.0, 0.0, 0.0, -1.0]) / math.sqrt(2))
    for distance in range(1, 12):
        depth = (distance + 2) // 2
        history = prepare_reference(distance)
        assert len(history) == depth == exhaust_causal_cones(distance)
        before = max((abs(np.trace(YY @ rho)) for rho in history[:-1]), default=0)
        after = trace_distance(history[-1], pure_reference)
        assert before < 3e-14 and after < 3e-14
        circuit.append([distance, depth, before, after])

    full_match = float(np.max(np.abs(probabilities(prepare_reference(11)[-1]) - ideal)))
    assert full_match < 3e-14

    phase_family = []
    for alignment in (-1.0, 0.0, 0.17, 0.77, 1.0):
        state = (np.eye(4) + alignment * YY) / 4
        ordinary_observations = max(
            abs(np.trace((state - np.eye(4) / 4) @ kron(a, c)))
            for a, c in itertools.product((I, X, Z), repeat=2)
        )
        assert ordinary_observations < 3e-14
        components = bell_components(probabilities(state))
        assert np.allclose(components, math.sqrt(2) * np.array([2, 1 + alignment, 1 + alignment]),
                           atol=2e-14, rtol=0)
        noisy = bell_components(probabilities(state, (0.96, 0.9)))
        assert np.allclose(noisy, 0.96 * 0.9 * components, atol=2e-14, rtol=0)
        phase_family.append([alignment, float(components.sum()), trace_distance(state, np.eye(4) / 4),
                             float(ordinary_observations)])

    thermodynamics = []
    for distance in (2, 5, 10, 17):
        beta_j = 0.9
        canonical = direct_gibbs_reference(distance, beta_j)
        analytic = math.tanh(beta_j) ** distance
        assert abs(canonical - analytic) < 3e-14
        thermodynamics.append([distance, beta_j, canonical, analytic])
    q_bench = PUBLISHED_SCORE / (2 * math.sqrt(2)) - 2
    benchmark_scores = [2 * math.sqrt(2) * (2 + q_bench**multiple) for multiple in (1, 2, 4)]

    time_bounds = []
    for distance, exposure in (
        (9, Fraction(1, 2)),
        (15, Fraction(1)),
        (17, Fraction(1)),
        (21, Fraction(1)),
        (33, Fraction(2)),
        (101, Fraction(5)),
    ):
        drift = float(cut_bound(distance, exposure))
        delta_max = (LOWER_SCORE - B_REAL) / (12 * math.sqrt(2)) - drift
        time_bounds.append([distance, float(exposure), drift,
                            min(B_COMPLEX, B_REAL + 12 * math.sqrt(2) * drift), delta_max])

    return {
        "published_score_benchmark": PUBLISHED_SCORE,
        "illustrative_score_floor": LOWER_SCORE,
        "conservative_real_separable_score_cap": B_REAL,
        "ideal_complex_score": score,
        "two_rebit_bound": check_two_rebit_bound(),
        "ideal_born_distribution_max_error_matched_real": full_match,
        "circuit_columns": ["distance", "first_depth", "max_earlier_alignment", "final_reference_distance"],
        "circuit": circuit,
        "reference_columns": ["alignment", "matched_score", "distance_to_product", "local_moment_error"],
        "reference_family": phase_family,
        "gibbs_columns": ["distance", "beta_J", "direct", "transfer_matrix"],
        "gibbs": thermodynamics,
        "score_benchmark_replay_in_ising_model_at_L_2L_4L": benchmark_scores,
        "time_bound_columns": ["distance", "JT", "cut_trace_bound", "real_score_cap_at_zero_seed_distance",
                               "max_seed_distance_for_strict_rejection_at_score_floor"],
        "time_bounds": time_bounds,
        "dynamics_columns": ["distance", "JT", "observed_cut_trace_distance", "upper_bound"],
        "dynamics": test_continuous_dynamics(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results.json"))
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

