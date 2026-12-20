"""Replay the finite GRUT first-realization model and its matched control."""

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np


FIRST_SEED = 20261213
DIRECTION_TRIALS = 262_144
FRAME_TRIALS = 8_192


def lorentz_product(left, right):
    return left[..., 0] * right[..., 0] - np.sum(left[..., 1:] * right[..., 1:], axis=-1)


def proper_radius(record):
    return np.sqrt(lorentz_product(record, record))


def boost(vector, frame):
    """Send the rest-frame time axis to the future unit vector frame."""
    temporal = vector[..., 0]
    spatial = vector[..., 1:]
    frame_space = frame[..., 1:]
    parallel = np.sum(frame_space * spatial, axis=-1)
    result_time = frame[..., 0] * temporal + parallel
    correction = temporal + parallel / (frame[..., 0] + 1)
    result_space = spatial + correction[..., None] * frame_space
    return np.concatenate([result_time[..., None], result_space], axis=-1)


def random_directions(rng, count):
    draws = rng.normal(size=(count, 3))
    return draws / np.linalg.norm(draws, axis=1)[:, None]


def realization(record, direction_in_rest_frame, tick=1.0):
    shape = direction_in_rest_frame.shape[:-1] + (1,)
    rest_increment = tick * np.concatenate([np.ones(shape), direction_in_rest_frame], axis=-1)
    return boost(rest_increment, record / proper_radius(record)[..., None])


def realizer_in_seed_frame(record, directions, tick=1.0):
    """Keep directions uniform in the seed frame and match current rest cost."""
    null_rays = np.concatenate([np.ones(directions.shape[:-1] + (1,)), directions], axis=-1)
    frame = record / proper_radius(record)[..., None]
    cost = lorentz_product(frame, null_rays)
    return tick * null_rays / cost[..., None]


def radii(initial_radius, steps, tick=1.0):
    chain = [initial_radius]
    for _ in range(steps):
        current = chain[-1]
        chain.append(math.sqrt(current * (current + 2 * tick)))
    return np.array(chain)


def radial_intervals(chain):
    increments = np.log(chain[1:] / chain[:-1])
    low, high = [0.0], [0.0]
    for step in increments:
        low.append(max(0.0, low[-1] - step, step - high[-1]))
        high.append(high[-1] + step)
    return increments, np.array(low), np.array(high)


def perpendicular(direction):
    axis = np.eye(3)[np.argmin(np.abs(direction))]
    difference = axis - (axis @ direction) * direction
    return difference / np.linalg.norm(difference)


def build_path(start, target, steps):
    """Construct one controlled positive-cost continuation to target."""
    start_radius = float(proper_radius(start))
    chain = radii(start_radius, steps)
    increments, lower, upper = radial_intervals(chain)
    if not math.isclose(float(proper_radius(target)), chain[-1], abs_tol=2e-10, rel_tol=0):
        raise ValueError("Target is off the terminal radius")
    start_frame = start / start_radius
    inverse = start_frame * np.array([1, -1, -1, -1])
    target_in_rest_frame = boost(target / chain[-1], inverse)
    distance = float(np.arcsinh(np.linalg.norm(target_in_rest_frame[1:])))
    if distance < lower[-1] - 2e-12 or distance > upper[-1] + 2e-12:
        raise ValueError("Target is outside the reachable radial interval")

    units = np.zeros((steps + 1, 4))
    units[-1] = target_in_rest_frame
    for j in range(steps - 1, -1, -1):
        step = increments[j]
        left = max(lower[j], abs(distance - step))
        right = min(upper[j], distance + step)
        if left > right + 2e-12:
            raise AssertionError("Spherical intersection is empty")
        previous_distance = (left + right) / 2
        if j == 0 or previous_distance < 2e-12:
            direction = np.zeros(3)
        elif distance < 2e-12:
            direction = np.array([1.0, 0.0, 0.0])
        else:
            axis = units[j + 1, 1:] / np.linalg.norm(units[j + 1, 1:])
            cos_angle = (
                math.cosh(previous_distance) * math.cosh(distance) - math.cosh(step)
            ) / (math.sinh(previous_distance) * math.sinh(distance))
            if abs(cos_angle) > 1 + 3e-10:
                raise AssertionError("Invalid spherical intersection")
            cos_angle = min(1.0, max(-1.0, cos_angle))
            sin_angle = math.sqrt(1 - cos_angle**2)
            direction = cos_angle * axis + sin_angle * perpendicular(axis)
        units[j, 0] = math.cosh(previous_distance)
        units[j, 1:] = math.sinh(previous_distance) * direction
        distance = previous_distance

    result = chain[:, None] * boost(units, start_frame)
    assert np.allclose(result[0], start, atol=2e-11, rtol=0)
    assert np.allclose(result[-1], target, atol=2e-11, rtol=0)
    return result


def path_errors(path):
    increments = path[1:] - path[:-1]
    nullness = np.max(np.abs(lorentz_product(increments, increments)))
    costs = lorentz_product(path[:-1], increments) / proper_radius(path[:-1])
    assert np.all(increments[:, 0] > 0)
    return float(nullness), float(np.max(np.abs(costs - 1)))


def reachability(rng):
    seed = np.array([1.0, 0.0, 0.0, 0.0])
    chain = radii(1.0, 16)
    _, lower, upper = radial_intervals(chain)
    assert lower[1] > 0 and lower[2] > 0 and np.all(lower[3:] == 0)
    assert np.max(np.abs(upper - np.log(chain))) < 2e-15

    for early in (1, 2):
        try:
            build_path(seed, chain[early] * seed, early)
        except ValueError:
            continue
        raise AssertionError("A forbidden early rest-frame target was accepted")

    largest = np.zeros(2)
    total = 0
    rows = []
    for step in (1, 2, 3, 4, 8, 16):
        samples = np.r_[lower[step], upper[step], rng.uniform(lower[step], upper[step], 48)]
        for distance, direction in zip(samples, random_directions(rng, len(samples)), strict=True):
            target = chain[step] * np.r_[math.cosh(distance), math.sinh(distance) * direction]
            largest = np.maximum(largest, path_errors(build_path(seed, target, step)))
            total += 1
        rows.append([step, float(chain[step]), float(lower[step]), float(upper[step])])
    assert max(largest) < 2e-9
    return {
        "columns": ["stage", "proper_radius", "min_rapidity", "max_rapidity"],
        "shells": rows,
        "constructed_paths": total,
        "max_null_error": float(largest[0]),
        "max_rest_cost_error": float(largest[1]),
    }


def shared_record():
    seed = np.array([1.0, 0.0, 0.0, 0.0])
    first_a = np.array([2.0, 1.0, 0.0, 0.0])
    first_b = np.array([2.0, -1.0, 0.0, 0.0])
    first_radius = float(proper_radius(first_a))
    distance = math.acosh(float(lorentz_product(first_a, first_b)) / first_radius**2)
    necessary_radius = first_radius * math.exp(distance / 2)
    next_radii = radii(first_radius, 2)
    assert next_radii[1] < necessary_radius < next_radii[2]
    meeting = next_radii[2] * seed
    path_a = np.vstack([seed, build_path(first_a, meeting, 2)])
    path_b = np.vstack([seed, build_path(first_b, meeting, 2)])
    assert max(path_errors(path_a) + path_errors(path_b)) < 1e-12
    assert np.max(np.abs(path_a[-1] - path_b[-1])) < 1e-12
    return {
        "stage": 3,
        "required_radius": necessary_radius,
        "stage_two_radius": float(next_radii[1]),
        "stage_three_radius": float(next_radii[2]),
        "path_a": path_a.tolist(),
        "path_b": path_b.tolist(),
        "endpoint_agreement_max_error": float(np.max(np.abs(path_a[-1] - path_b[-1]))),
    }


def earliest_meeting(rng):
    """Create a common retained record for two coordinated first branches."""
    seed = np.array([1.0, 0.0, 0.0, 0.0])
    chain = radii(1.0, 3)
    first_radius = chain[1]
    stage_two_rapidity = math.log(chain[2] / first_radius)
    cut = 7 - 4 * math.sqrt(3)
    result = {"stage_two": 0, "stage_three": 0}
    errors = np.zeros(2)
    cosines = np.r_[np.linspace(-1.0, 0.999, 240), cut - 1e-7, cut, cut + 1e-7]
    for cosine in cosines:
        first = np.array([2.0, 1.0, 0.0, 0.0])
        second = np.array([2.0, cosine, math.sqrt(1 - cosine**2), 0.0])
        first_frame, second_frame = first / first_radius, second / first_radius
        distance = math.acosh(float(lorentz_product(first_frame, second_frame)))
        midpoint = first_frame + second_frame
        midpoint /= proper_radius(midpoint)
        if distance / 2 <= stage_two_rapidity + 5e-14:
            assert cosine >= cut - 1e-10
            result["stage_two"] += 1
            height = math.acosh(max(1.0, math.cosh(stage_two_rapidity) / math.cosh(distance / 2)))
            inverse = midpoint * np.array([1, -1, -1, -1])
            axis = boost(first_frame, inverse)[1:]
            axis /= np.linalg.norm(axis)
            side = perpendicular(axis)
            other_side = np.cross(axis, side)
            phase = rng.uniform(0, 2 * math.pi)
            transverse = math.cos(phase) * side + math.sin(phase) * other_side
            target = chain[2] * boost(np.r_[math.cosh(height), math.sinh(height) * transverse], midpoint)
            direct_first = np.vstack([seed, first, target])
            direct_second = np.vstack([seed, second, target])
        else:
            assert cosine < cut
            result["stage_three"] += 1
            target = chain[3] * midpoint
            direct_first = np.vstack([seed, build_path(first, target, 2)])
            direct_second = np.vstack([seed, build_path(second, target, 2)])
        for path in (direct_first, direct_second):
            errors = np.maximum(errors, path_errors(path))
            assert np.max(np.abs(path[-1] - target)) < 2e-12

    assert max(errors) < 2e-10
    return {
        "constructed_pairs": len(cosines),
        "stage_two_cosine_threshold": cut,
        "stage_two_angle_degrees": math.degrees(math.acos(cut)),
        "stage_two_access_probability_uniform_first_directions": (1 - cut) / 2,
        "counts_in_angle_grid": result,
        "max_null_error": float(errors[0]),
        "max_rest_cost_error": float(errors[1]),
    }


def matrix_check(rng):
    pauli = np.array([
        [[1, 0], [0, 1]],
        [[0, 1], [1, 0]],
        [[0, -1j], [1j, 0]],
        [[1, 0], [0, -1]],
    ])
    matrix_error = 0.0
    invariant_error = 0.0
    for space, direction in zip(rng.normal(size=(40, 3)), random_directions(rng, 40), strict=True):
        record = np.r_[math.sqrt(2 + space @ space), space]
        frame = record / proper_radius(record)
        hermitian = np.einsum("i,ijk->jk", frame, pauli)
        eigenvalues, eigenvectors = np.linalg.eigh(hermitian)
        positive_sqrt = (eigenvectors * np.sqrt(eigenvalues)) @ eigenvectors.conj().T
        null = np.einsum("i,ijk->jk", np.r_[1.0, direction], pauli)
        expected = positive_sqrt @ null @ positive_sqrt
        increment = realization(record, direction)
        actual = np.einsum("i,ijk->jk", increment, pauli)
        matrix_error = max(matrix_error, float(np.max(np.abs(actual - expected))))
        other = np.r_[math.sqrt(2), direction]
        inner = lorentz_product(boost(record, other), boost(increment, other))
        invariant_error = max(invariant_error, float(abs(inner - proper_radius(record))))
    assert max(matrix_error, invariant_error) < 3e-13
    return {"matrix_vs_vector_error": matrix_error, "boosted_cost_error": invariant_error}


def binomial_tail(trials, threshold, probability):
    numerator, denominator = probability.numerator, probability.denominator
    terms = (
        math.comb(trials, count)
        * numerator**count
        * (denominator - numerator)**(trials - count)
        for count in range(threshold, trials + 1)
    )
    return Fraction(sum(terms), denominator**trials)


def directional_test(rng):
    count = DIRECTION_TRIALS
    first = random_directions(rng, count)
    fresh = random_directions(rng, count)
    current = np.c_[np.full(count, 2.0), first]
    proposals = {"current_frame": realization(current, fresh), "seed_frame": realizer_in_seed_frame(current, fresh)}
    output = {}
    detector = np.linspace(-1, 1, 21)
    beta = 0.5
    for law, increments in proposals.items():
        error = np.max(np.abs(lorentz_product(current, increments) / proper_radius(current) - 1))
        assert error < 1e-13
        orientation = increments[:, 1:] / increments[:, :1]
        cos_angle = np.sum(first * orientation, axis=1)
        score = float(np.mean(cos_angle > 0))
        mean = float(np.mean(cos_angle))
        prediction = Fraction(3, 4) if law == "current_frame" else Fraction(1, 2)
        theoretical_mean = 2 - 1.5 * math.log(3) if law == "current_frame" else 0.0
        expected = (1 + (detector - beta) / (1 - beta * detector)) / 2 if law == "current_frame" else (1 + detector) / 2
        observed = np.searchsorted(np.sort(cos_angle), detector, side="right") / count
        cdf_error = float(np.max(np.abs(observed - expected)))
        assert abs(score - float(prediction)) < 0.005 and cdf_error < 0.006
        output[law] = {
            "forward_exact": str(prediction),
            "forward_replay": score,
            "cosine_mean_exact": theoretical_mean,
            "cosine_mean_replay": mean,
            "max_cdf_error_at_21_points": cdf_error,
            "max_rest_cost_error": float(error),
        }

    trials, threshold = 128, 82
    test = {
        "trials": trials,
        "forward_threshold": threshold,
        "seed_frame_upper_tail": float(binomial_tail(trials, threshold, Fraction(1, 2))),
        "current_frame_power": float(binomial_tail(trials, threshold, Fraction(3, 4))),
        "current_frame_power_with_5_percent_symmetric_sign_error": float(
            binomial_tail(trials, threshold, Fraction(29, 40))
        ),
    }
    return {"trials_per_simulated_arm": count, **output, "prospective_count_test": test}


def persistent_frame(rng):
    steps = 256
    chain = radii(1.0, steps)
    frame = np.zeros((FRAME_TRIALS, 4))
    frame[:, 0] = 1.0
    exact_mean, exact_second = 1.0, 1.0
    rows = []
    for j in range(steps):
        transverse = 1 / chain[j + 1]
        longitudinal = math.sqrt(1 + transverse**2)
        exact_mean *= longitudinal
        exact_second = (1 + 4 * transverse**2 / 3) * exact_second - transverse**2 / 3
        rays = np.c_[np.zeros(FRAME_TRIALS), random_directions(rng, FRAME_TRIALS)]
        frame = longitudinal * frame + transverse * boost(rays, frame)
        if j + 1 in (1, 8, 64, steps):
            assert np.max(np.abs(lorentz_product(frame, frame) - 1)) < 1e-11
            mean = float(np.mean(frame[:, 0]))
            second = float(np.mean(frame[:, 0]**2))
            assert abs(mean - exact_mean) < 0.02 and abs(second - exact_second) < 0.04
            rows.append([j + 1, exact_mean, mean, exact_second, second])
    return {
        "paths": FRAME_TRIALS,
        "columns": ["stage", "mean_gamma_exact", "mean_gamma_replay", "gamma_squared_mean_exact", "gamma_squared_mean_replay"],
        "moments": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results.json"))
    options = parser.parse_args()
    rng = np.random.default_rng(FIRST_SEED)
    results = {
        "seed": FIRST_SEED,
        "matrix_check": matrix_check(rng),
        "reachability": reachability(rng),
        "shared_record": shared_record(),
        "earliest_meeting": earliest_meeting(np.random.default_rng(FIRST_SEED + 1)),
        "directional_test": directional_test(rng),
        "persistent_frame": persistent_frame(rng),
    }
    options.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

