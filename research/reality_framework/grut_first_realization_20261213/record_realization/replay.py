"""Verify realization by two retained-record probes and a matched one-probe control."""

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np


BETA = 0.5
GRID_SIZE = 512
CLOCK_TICKS = 128
TRIALS = 65_536
SEED = 20261213


def grid_centers(size):
    return 2 * (np.arange(size) + 0.5) / size - 1


def stationary(reset_probabilities):
    inverse = 1 / reset_probabilities
    probabilities = inverse / inverse.sum()
    # Detailed balance for uniform proposals.
    traffic = probabilities * reset_probabilities
    assert np.max(np.abs(traffic - traffic[0])) < 2e-15
    return probabilities


def propagate(distribution, reset, ticks):
    for _ in range(ticks):
        outflow = distribution * reset
        distribution = distribution - outflow + outflow.sum() / len(reset)
    return distribution


def trial_sample(rng, rejection, copied, throttle):
    labels = np.full(TRIALS, len(rejection) - 1, dtype=np.int64)
    replacements = 0
    for _ in range(CLOCK_TICKS):
        fail_a = rng.random(TRIALS) < rejection[labels]
        if copied:
            fail_b = fail_a
            refresh = fail_a & fail_b & (rng.random(TRIALS) < throttle)
        else:
            fail_b = rng.random(TRIALS) < rejection[labels]
            refresh = fail_a & fail_b
        selected = int(refresh.sum())
        labels[refresh] = rng.integers(0, len(rejection), size=selected)
        replacements += selected
    return labels, replacements / (TRIALS * CLOCK_TICKS)


def cap_probability(cosine, beta):
    return (1 - cosine) * (1 + beta) / (2 * (1 - beta * cosine))


def copied_cap(cosine, beta):
    return math.log((1 - beta * cosine) / (1 - beta)) / math.log((1 + beta) / (1 - beta))


def increment_checks(cosines, rng):
    azimuth = rng.uniform(0, 2 * math.pi, size=len(cosines))
    radial = np.sqrt(1 - cosines**2)
    unit = np.column_stack((radial * np.cos(azimuth), radial * np.sin(azimuth), cosines))
    # X_1 has coordinates (2, 0, 0, 1) in units of the first contrast.
    frame_gamma = 2 / math.sqrt(3)
    time = 1 / (frame_gamma * (1 - BETA * cosines))
    space = time[:, None] * unit
    null_error = float(np.max(np.abs(time**2 - np.sum(space**2, axis=1))))
    cost_error = float(np.max(np.abs((2 * time - space[:, 2]) / math.sqrt(3) - 1)))
    radius_squared = (2 + time)**2 - np.sum((space + [0, 0, 1])**2, axis=1)
    radius_error = float(np.max(np.abs(radius_squared - (3 + 2 * math.sqrt(3)))))
    assert max(null_error, cost_error, radius_error) < 3e-14
    return {"null_error": null_error, "rest_cost_error": cost_error, "second_radius_squared_error": radius_error}


def stationary_test(rng):
    z = grid_centers(GRID_SIZE)
    s = (1 - BETA * z) / 2
    pair_reset = s**2
    pair_rate = 1 / np.mean(1 / pair_reset)
    copied_rate = 1 / np.mean(1 / s)
    throttle = pair_rate / copied_rate
    start = np.zeros(GRID_SIZE)
    start[-1] = 1
    controls = {
        "independent": (pair_reset, False, 1.0, cap_probability(0, BETA), cap_probability(0.5, BETA)),
        "copied_and_rate_matched": (throttle * s, True, throttle, copied_cap(0, BETA), copied_cap(0.5, BETA)),
    }
    result = {}
    saved_labels = None
    for name, (reset, copied, rate_factor, forward, cap) in controls.items():
        limit = stationary(reset)
        final = propagate(start, reset, CLOCK_TICKS)
        distance = float(np.abs(limit - final).sum() / 2)
        mixing_bound = (1 - float(reset.min()))**CLOCK_TICKS
        sampled, average_refresh = trial_sample(rng, s, copied, rate_factor)
        forward_replay = float(np.mean(z[sampled] > 0))
        cap_replay = float(np.mean(z[sampled] > 0.5))
        paired = sampled.reshape(-1, 2)
        side_a, side_b = (z[paired] > 0).T
        assert abs(float(limit[z > 0].sum()) - forward) < 1e-5
        assert abs(float(limit[z > 0.5].sum()) - cap) < 1e-5
        assert distance < mixing_bound + 1e-14
        assert abs(forward_replay - forward) < 0.007
        assert abs(cap_replay - cap) < 0.007
        result[name] = {
            "continuous_forward": forward,
            "continuous_cap_cosine_0_5": cap,
            "grid_forward": float(limit[z > 0].sum()),
            "grid_cap_cosine_0_5": float(limit[z > 0.5].sum()),
            "forward_replay": forward_replay,
            "cap_replay": cap_replay,
            "two_history_hemisphere_agreement": forward**2 + (1 - forward)**2,
            "two_history_hemisphere_agreement_replay": float(np.mean(side_a == side_b)),
            "grid_stationary_refresh_rate": float(limit @ reset),
            "transient_mean_refresh_rate_replay": average_refresh,
            "fixed_tick_tv_from_stationary": distance,
            "minorization_tv_bound": mixing_bound,
        }
        if not copied:
            saved_labels = sampled
    result["copied_control_throttle"] = float(throttle)
    assert abs(result["independent"]["grid_stationary_refresh_rate"]
               - result["copied_and_rate_matched"]["grid_stationary_refresh_rate"]) < 2e-15
    result["increment_check"] = increment_checks(z[saved_labels], rng)
    return result


def independent_history_meeting():
    """Propagate two local memories and absorb a jointly read matching label."""
    size = 32
    s = (1 - BETA * grid_centers(size)) / 2
    pair_rate = 1 / np.mean(1 / s**2)
    controls = {
        "independent_probes": s**2,
        "copied_and_rate_matched": (pair_rate * np.mean(1 / s)) * s,
    }
    result = {}
    for name, reset in controls.items():
        transition = np.diag(1 - reset) + reset[:, None] / size
        pi = stationary(reset)
        occupancy = float(pi @ pi)
        entry_probability = (1 - 1 / size) * (2 * pair_rate - pair_rate**2) / size
        departure = float(pi**2 @ (1 - np.sum(transition**2, axis=1)))
        off_diagonal = np.outer(pi, pi) - np.diag(pi**2)
        arrival = float(np.trace(transition.T @ off_diagonal @ transition))
        assert max(abs(departure - entry_probability), abs(arrival - entry_probability)) < 2e-15
        surviving = np.zeros((size, size))
        surviving[0, -1] = 1
        arrivals = []
        for tick in range(1, 513):
            surviving = transition.T @ surviving @ transition
            np.fill_diagonal(surviving, 0)
            if tick in (32, 128, 512):
                arrived = 1 - float(surviving.sum())
                guaranteed = 1 - (1 - float(reset.min())**2 / size)**tick
                assert arrived >= guaranteed - 2e-13
                arrivals.append({"tick": tick, "registered_match_probability": arrived, "uniform_lower_bound": guaranteed})
        result[name] = {
            "independent_stationary_match": occupancy,
            "stationary_match_entry_probability": entry_probability,
            "mean_match_duration_ticks": occupancy / entry_probability,
            "first_match_by_tick": arrivals,
        }
    return {"polar_labels": size, **result}


def transform_axes(state, matrix, axes):
    positions = tuple(range(len(axes)))
    moved = np.moveaxis(state, axes, positions)
    transformed = matrix @ moved.reshape(matrix.shape[1], -1)
    return np.moveaxis(transformed.reshape(moved.shape), positions, axes)


def flag_writer(state, projectors, copied):
    flip = np.array([[0.0, 1.0], [1.0, 0.0]])
    identity = np.eye(2)
    controlled_flip = np.diag([1.0, 1.0, 0.0, 0.0]) + np.kron(np.diag([0.0, 1.0]), flip)
    updated = np.empty_like(state)
    for label, projector in enumerate(projectors):
        # Local register order drops the outer candidate axis here.
        gate = np.kron(projector, identity) + np.kron(identity - projector, flip)
        block = transform_axes(state[label], gate, (1, 5))
        if copied:
            block = transform_axes(block, controlled_flip, (5, 6))
        else:
            block = transform_axes(block, gate, (3, 6))
        updated[label] = block
    return updated


def undo_flag_writer(state, projectors, copied):
    # The independent writes commute. In the copied arm undo the copy first.
    if not copied:
        return flag_writer(state, projectors, copied)
    flip = np.array([[0.0, 1.0], [1.0, 0.0]])
    controlled_flip = np.diag([1.0, 1.0, 0.0, 0.0]) + np.kron(np.diag([0.0, 1.0]), flip)
    out = np.empty_like(state)
    for label, projector in enumerate(projectors):
        block = transform_axes(state[label], controlled_flip, (5, 6))
        gate = np.kron(projector, np.eye(2)) + np.kron(np.eye(2) - projector, flip)
        out[label] = transform_axes(block, gate, (1, 5))
    return out


def conditional_swap(state):
    updated = state.copy()
    selected = np.s_[:, :, :, :, :, :, 1, 1, :, :]
    updated[selected] = state[selected].swapaxes(0, 1)
    return updated


def write_readers(state, sign):
    updated = np.empty_like(state)
    for label in range(len(state)):
        updated[label] = np.roll(state[label], (sign * label, sign * label), axis=(-2, -1))
    return updated


def closed_unitary_check():
    z = grid_centers(4)
    phases = np.array([0.3, 0.8, -0.7, 1.1])
    vectors = np.column_stack((np.sqrt((1 + z) / 2), np.exp(1j * phases) * np.sqrt((1 - z) / 2)))
    projectors = vectors[:, :, None] * vectors.conj()[:, None, :]
    label_preparation = np.array([0.1, 0.2, 0.3, 0.4])
    proposals = np.ones(4) / 4
    purified_probe = np.diag(np.sqrt([(1 + BETA) / 2, (1 - BETA) / 2]))
    initial = np.zeros((4, 4, 2, 2, 2, 2, 2, 2, 4, 4), dtype=complex)
    initial[:, :, :, :, :, :, 0, 0, 0, 0] = np.einsum(
        "i,j,ab,cd->ijabcd", np.sqrt(label_preparation), np.sqrt(proposals), purified_probe, purified_probe
    )
    s = (1 - BETA * z) / 2
    results = {}
    for name, copied in (("independent", False), ("copied", True)):
        state = flag_writer(initial, projectors, copied)
        state = conditional_swap(state)
        state = write_readers(state, 1)
        observed = np.sum(np.abs(state)**2, axis=tuple(range(8)))
        reset = s if copied else s**2
        expected = label_preparation * (1 - reset) + (label_preparation @ reset) * proposals
        probability_error = float(np.max(np.abs(observed - np.diag(expected))))
        state = write_readers(state, -1)
        state = conditional_swap(state)
        state = undo_flag_writer(state, projectors, copied)
        reversal_error = float(np.linalg.norm(state - initial))
        assert max(probability_error, reversal_error) < 2e-14
        results[name] = {
            "reader_disagreement_probability": float(observed[~np.eye(len(z), dtype=bool)].sum()),
            "max_joint_output_probability_error": probability_error,
            "unitary_reversal_norm_error": reversal_error,
        }
    return results


def binomial_tail(trials, threshold, p):
    a, b = p.numerator, p.denominator
    return Fraction(sum(math.comb(trials, j) * a**j * (b - a)**(trials - j)
                        for j in range(threshold, trials + 1)), b**trials)


def precision_budget():
    error = 0.005
    min_q = (1 - BETA)**2 / 4
    relative_error = error / min_q
    # Midpoint rule errors on the positive hemisphere and whole sphere,
    # after reducing the axially symmetric integrals to the z coordinate.
    grid_spacing = 2 / GRID_SIZE
    pair_grid_error = (1 + 2 * cap_probability(0, BETA)) * grid_spacing**2 / (8 / 3 - 2 * grid_spacing**2)
    copied = copied_cap(0, BETA)
    copied_grid_error = (1 + 2 * copied) * grid_spacing**2 / (6 * (2 * math.log(3) - grid_spacing**2 / 3))
    clean = cap_probability(0, BETA) - pair_grid_error
    low = clean * (1 - relative_error) / (clean * (1 - relative_error) + (1 - clean) * (1 + relative_error))
    transient = (1 - min_q + error)**CLOCK_TICKS
    grid_s = (1 - BETA * grid_centers(GRID_SIZE)) / 2
    nominal_throttle = np.mean(1 / grid_s) / np.mean(1 / grid_s**2)
    # The matched mean refresh rate can itself fall under the allowed error.
    copied_min_q = (1 - relative_error) * nominal_throttle * float(grid_s.min())
    copied_transient = (1 - copied_min_q)**CLOCK_TICKS
    assert low - transient > 0.718
    assert copied + copied_grid_error + copied_transient < 0.632
    trials, threshold = 800, 546
    return {
        "per_direction_reset_probability_error": error,
        "pair_midpoint_error_bound": pair_grid_error,
        "copied_midpoint_error_bound": copied_grid_error,
        "stationary_forward_lower": low,
        "128_tick_tv_bound": transient,
        "finite_tick_forward_lower": low - transient,
        "finite_tick_copied_forward_upper": copied + copied_grid_error + copied_transient,
        "prospective_independent_episodes": trials,
        "forward_threshold": threshold,
        "null_tail_at_0_632": float(binomial_tail(trials, threshold, Fraction(632, 1000))),
        "power_at_0_718": float(binomial_tail(trials, threshold, Fraction(718, 1000))),
    }


def cap_race(rng):
    threshold = 0.5
    trials = 100_000
    rows = {}
    for beta in (-0.5, 0.0, 0.5):
        probability = (1 + beta) / 2
        pending = np.arange(trials)
        yes = 0
        probes = 0
        while pending.size:
            raised = rng.random(pending.size) < probability
            mark = rng.random(pending.size) < ((1 + threshold) / 2 - threshold * raised)
            probes += pending.size
            yes += int(np.sum(raised & mark))
            pending = pending[~mark]
        target = cap_probability(threshold, beta)
        expected_probes = 2 / (1 - beta * threshold)
        assert abs(yes / trials - target) < 0.005
        assert abs(probes / trials - expected_probes) < 0.03
        rows[str(beta)] = {
            "cap_probability": target,
            "replay": yes / trials,
            "expected_probes": expected_probes,
            "mean_probes_replay": probes / trials,
        }
    return rows


def midpoint_check():
    probabilities = [Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)]
    square = [p**2 for p in probabilities]
    excess = (square[0] + square[2]) / 2 - square[1]
    assert excess == Fraction(1, 16)
    return {"negative_probe_probabilities": [str(p) for p in probabilities],
            "independent_refresh_probabilities": [str(p) for p in square],
            "extreme_mean_minus_neutral": str(excess)}


def direction_dimension_check():
    # Compare the spherical area ratio with the inverse refresh hazard.
    z = np.linspace(-0.95, 0.95, 101)
    moving_cosine = (z - BETA) / (1 - BETA * z)
    derivative = (1 - BETA**2) / (1 - BETA * z)**2
    results = []
    for dimensions in (2, 3, 4, 5):
        area_ratio = derivative * ((1 - moving_cosine**2) / (1 - z**2))**((dimensions - 3) / 2)
        area_ratio /= area_ratio[len(z) // 2]
        refresh_ratio = (1 - BETA * z)**(-(dimensions - 1))
        error = float(np.max(np.abs(area_ratio - refresh_ratio)))
        two_probe_error = float(np.max(np.abs(area_ratio - (1 - BETA * z)**-2)))
        assert error < 1e-12
        assert dimensions == 3 or two_probe_error > 0.1
        results.append({"direction_space_dimension": dimensions, "independent_probe_count": dimensions - 1,
                        "covariant_weight_error": error, "two_probe_weight_error": two_probe_error})
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results.json"))
    args = parser.parse_args()
    rng = np.random.default_rng(SEED)
    result = {
        "seed": SEED,
        "clock_ticks": CLOCK_TICKS,
        "trials_per_stationary_arm": TRIALS,
        "angular_grid_size": GRID_SIZE,
        "direction_readout": stationary_test(rng),
        "independent_history_meeting": independent_history_meeting(),
        "closed_unitary_readout": closed_unitary_check(),
        "midpoint_check": midpoint_check(),
        "direction_dimension_check": direction_dimension_check(),
        "precision_budget": precision_budget(),
        "cap_race": cap_race(rng),
    }
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

