"""Compare finite two-witness renewal with GRUT's ideal cumulative record walk."""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

# Use the archived first-realization geometry for both experimental arms.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from replay import boost, lorentz_product, radii, random_directions


SEED = 20261214
PATHS = 8192
STAGES = 256
CHECKPOINTS = (2, 16, 64, 256)
TICKS = (8, 32, 128)


def frame_directions(rng, frames):
    rest = np.column_stack([np.ones(len(frames)), random_directions(rng, len(frames))])
    boosted = boost(rest, frames)
    return boosted[:, 1:] / boosted[:, :1]


def seed_frame_renewal(rng, labels, velocity, ticks):
    """Realize the exact tick chain, skipping waits with no replacement."""
    selected = np.array(labels, copy=True)
    refreshed = np.zeros(len(labels), dtype=bool)
    remaining = np.full(len(labels), ticks, dtype=np.int64)
    pending = np.arange(len(labels))
    while pending.size:
        negative = (1 - np.sum(velocity[pending] * selected[pending], axis=1)) / 2
        probability = negative**2
        waits = rng.geometric(probability)
        changes = waits <= remaining[pending]
        pending = pending[changes]
        remaining[pending] -= waits[changes]
        selected[pending] = random_directions(rng, len(pending))
        refreshed[pending] = True
        pending = pending[remaining[pending] > 0]
    return selected, refreshed


def path_summary(record, radius, stage, readout):
    frame = record / radius
    gamma = frame[:, 0]
    beta = np.linalg.norm(frame[:, 1:], axis=1) / gamma
    # Consecutive pairs are independent histories of the same protocol.
    relative_gamma = lorentz_product(frame[::2], frame[1::2])
    relative_rapidity = np.arccosh(np.maximum(relative_gamma, 1))
    return {
        "stage": stage,
        "mean_gamma": float(gamma.mean()),
        "mean_gamma_standard_error": float(gamma.std(ddof=1) / math.sqrt(len(gamma))),
        "median_beta": float(np.median(beta)),
        "beta_above_0_95": float(np.mean(beta > 0.95)),
        "median_pair_relative_rapidity": float(np.median(relative_rapidity)),
        "mean_pair_relative_gamma": float(relative_gamma.mean()),
        **readout,
    }


def run_walk(name, ticks, first, chain, rng):
    count = len(first)
    record = np.column_stack([np.full(count, 2.0), first])
    labels = np.array(first, copy=True)
    no_refresh_ever = np.ones(count, dtype=bool)
    rows = []
    largest_radius_error = 0.0
    dipole_sum = 0.0
    persistence = (3 / 4)**ticks if ticks else 0.0

    for stage in range(2, STAGES + 1):
        previous_radius = chain[stage - 1]
        frame = record / previous_radius
        velocity = frame[:, 1:] / frame[:, :1]
        beta = np.linalg.norm(velocity, axis=1)

        if name == "ideal":
            selected = frame_directions(rng, frame)
            refreshed = np.ones(count, dtype=bool)
        elif name == "intrinsic_carry":
            refreshed = rng.random(count) >= persistence
            selected = labels.copy()
            selected[refreshed] = frame_directions(rng, frame[refreshed])
        else:
            initial = random_directions(rng, count) if name == "seed_fresh" else labels
            selected, refreshed = seed_frame_renewal(rng, initial, velocity, ticks)

        no_refresh_ever &= ~refreshed
        axis_projection = np.sum(velocity * selected, axis=1)
        lab_cosine = np.divide(axis_projection, beta, out=np.zeros(count), where=beta > 1e-14)
        rest_cosine = (lab_cosine - beta) / (1 - beta * lab_cosine)
        dipole_sum += float(rest_cosine.mean())
        forward_residual = (lab_cosine > 0).astype(float) - (1 + beta) / 2
        null = np.column_stack([np.ones(count), selected])
        cost = lorentz_product(frame, null)
        assert np.all(cost > 0)
        increment = null / cost[:, None]
        record += increment
        labels = selected
        error = np.max(np.abs(lorentz_product(record, record) / chain[stage]**2 - 1))
        largest_radius_error = max(largest_radius_error, float(error))

        if stage in CHECKPOINTS:
            rows.append(path_summary(record, chain[stage], stage, {
                "same_candidate_no_refresh_fraction": (
                    None if name == "seed_fresh" else float(np.mean(~refreshed))
                ),
                "no_refresh_since_first_fraction": (
                    None if name == "seed_fresh" else float(np.mean(no_refresh_ever))
                ),
                "forward_residual": float(np.mean(forward_residual)),
                "forward_residual_standard_error": float(np.std(forward_residual, ddof=1) / math.sqrt(count)),
                "rest_direction_dipole": float(rest_cosine.mean()),
                "rest_direction_dipole_standard_error": float(rest_cosine.std(ddof=1) / math.sqrt(count)),
            }))

    assert largest_radius_error < 1e-8
    return {
        "protocol": name,
        "ticks_per_stage": ticks,
        "mean_rest_direction_dipole_across_stages": dipole_sum / (STAGES - 1),
        "max_relative_squared_radius_error": largest_radius_error,
        "checkpoints": rows,
    }


def lock_certificate():
    # Straight histories preserve X dot L = 1 and have q_j = 1/(1+r_j^2)^2.
    cutoff = 16_384
    chain = radii(1.0, cutoff)
    hazard = (1 + chain[1:]**2)**-2
    min_increment = math.sqrt(3) - 1
    max_tail_q = (1 + min_increment * (cutoff + 1))**-4
    tail = 1 / (3 * min_increment * (1 + min_increment * cutoff)**3 * (1 - max_tail_q))
    log_product = float(np.log1p(-hazard).sum())
    rows = []
    for ticks in TICKS:
        by_last = math.exp(ticks * float(np.log1p(-hazard[:STAGES - 1]).sum()))
        upper = math.exp(ticks * log_product)
        lower = math.exp(ticks * (log_product - tail))
        rows.append({"ticks": ticks, "no_refresh_through_stage_256": by_last,
                     "no_refresh_forever_lower": lower, "no_refresh_forever_upper": upper})
    return {"product_terms": cutoff, "log_tail_bound_per_tick": tail, "rows": rows}


def frame_controls():
    # Collinear receiver and proposal velocities, both 1/2 relative to seed.
    nodes, weights = np.polynomial.legendre.leggauss(64)

    def hemispheres(power):
        left = (nodes - 1) / 2
        right = (nodes + 1) / 2
        left_mass = float(weights @ (1 - left / 2)**(-power))
        right_mass = float(weights @ (1 - right / 2)**(-power))
        return right_mass / (left_mass + right_mass)

    aligned = hemispheres(2)
    mismatch = hemispheres(4)
    assert abs(aligned - 3 / 4) < 2e-14
    assert abs(mismatch - 189 / 208) < 2e-14
    return {
        "aligned_stationary_forward": aligned,
        "moving_proposals_fixed_seed_probes_stationary_forward": mismatch,
        "one_tick_forward_from_forward_label_seed_calibration": 1 - (1 / 16) / 2,
        "one_tick_forward_from_forward_label_intrinsic_calibration": 1 - (1 / 4) / 4,
        "near_null_beta": 0.9,
        "128_tick_no_refresh_from_aligned_label_seed_calibration_at_beta_0_9": (1 - (1 - 0.9)**2 / 4)**128,
        "128_tick_no_refresh_intrinsic_calibration": (3 / 4)**128,
    }


def intrinsic_moments(chain, checkpoints, ticks):
    """Sum over the most recent refresh using the independent clock outcomes."""
    retention = (3 / 4)**ticks if ticks else 0.0
    means, seconds = np.ones(len(chain)), np.ones(len(chain))
    for n in range(1, len(chain)):
        # The first direction is always fresh. Later boundaries refresh
        # independently, so the last run length has a truncated geometric law.
        positions = np.arange(n)
        weights = (1 - retention) * retention**(n - 1 - positions)
        weights[0] = retention**(n - 1)
        rapidity = np.log(chain[n] / chain[:n])
        transverse = np.sinh(rapidity)**2
        means[n] = weights @ (np.cosh(rapidity) * means[:n])
        seconds[n] = weights @ ((1 + 4 * transverse / 3) * seconds[:n] - transverse / 3)

    rows = []
    for row in checkpoints:
        n = row["stage"]
        discrepancy = abs(row["mean_gamma"] - means[n])
        assert discrepancy < 5 * row["mean_gamma_standard_error"] + 1e-13
        rows.append({"stage": n, "mean_gamma": float(means[n]), "mean_squared_gamma": float(seconds[n])})
    return rows


def covariant_path_replay():
    """Track one intrinsic-clock history in two calibrations."""
    rng = np.random.default_rng(SEED + 31)
    global_frame = np.r_[math.cosh(0.92), math.sinh(0.92) * np.array([1, 2, -1]) / math.sqrt(6)]
    base = np.array([1.0, 0.0, 0.0, 0.0])
    changed = boost(base, global_frame)
    chain = radii(1.0, 64)
    error = 0.0
    uniform_error = 0.0
    ray = np.zeros(4)
    refreshes = 0
    for j, radius in enumerate(chain[:-1]):
        if j == 0 or rng.random() >= (3 / 4)**4:
            refreshes += 1
            draw = np.r_[1.0, random_directions(rng, 1)[0]]
            ray = boost(draw, base / radius)
            mapped_ray = boost(ray, global_frame)
            changed_inverse = changed / radius * np.array([1, -1, -1, -1])
            rest = boost(mapped_ray, changed_inverse)
            uniform_error = max(uniform_error, float(abs(rest[0] - 1)), float(abs(np.linalg.norm(rest[1:]) - 1)))
        mapped_ray = boost(ray, global_frame)
        # Same proposed null ray, with each receiver's own unit-cost normalization.
        base += ray / lorentz_product(base / radius, ray)
        changed += mapped_ray / lorentz_product(changed / radius, mapped_ray)
        error = max(error, float(np.max(np.abs(changed - boost(base, global_frame)))))
    assert max(error, uniform_error) < 3e-10
    return {"stages": 64, "refreshes": refreshes, "max_covariance_error": error,
            "max_transformed_rest_ray_error": uniform_error}


def fresh_seed_small_beta():
    beta, ticks = 1e-4, 8
    z, quadrature = np.polynomial.legendre.leggauss(64)
    q = (1 - beta * z)**2 / 4
    density = np.ones(len(z))
    for _ in range(ticks):
        density = (1 - q) * density + quadrature @ (q * density) / 2
    rest_dipole = quadrature @ (density * (z - beta) / (1 - beta * z)) / 2
    slope = -2 * (3 / 4)**ticks / 3
    assert abs(rest_dipole / beta - slope) < 2e-8
    return {"ticks": ticks, "beta": beta, "dipole_per_beta": float(rest_dipole / beta),
            "linear_response": slope}


def rest_carrier_resource():
    pauli_direction = np.array([[1.0, 2.0 + 1j], [2.0 - 1j, -1.0]]) / math.sqrt(6)
    rows = []
    for beta in (0.0, 0.5, 0.9, 0.99):
        source = (np.eye(2) + beta * pauli_direction) / 2
        values, vectors = np.linalg.eigh(source)
        whitening_filter = (vectors * np.sqrt(values[0] / values)) @ vectors.conj().T
        surviving = whitening_filter @ source @ whitening_filter.conj().T
        probability = float(np.trace(surviving).real)
        error = float(np.max(np.abs(surviving / probability - np.eye(2) / 2)))
        assert error < 3e-14 and abs(probability - (1 - beta)) < 3e-15
        rows.append({"beta": beta, "source_carrier_filter_pass": probability,
                     "max_conditioned_rest_state_error": error,
                     "mean_source_carriers_per_intrinsic_replacement": 8 / probability})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results.json"))
    options = parser.parse_args()
    chain = radii(1.0, STAGES)
    first = random_directions(np.random.default_rng(SEED), PATHS)
    protocols = [
        ("ideal", None),
        ("seed_carry", 8),
        ("seed_carry", 32),
        ("seed_carry", 128),
        ("seed_fresh", 8),
        ("intrinsic_carry", 8),
        ("intrinsic_carry", 32),
    ]
    rows = [
        run_walk(name, ticks, first, chain, np.random.default_rng(SEED + row + 1))
        for row, (name, ticks) in enumerate(protocols)
    ]
    for row in rows:
        if row["protocol"] in ("ideal", "intrinsic_carry"):
            row["exact_gamma_moments"] = intrinsic_moments(chain, row["checkpoints"], row["ticks_per_stage"])
    data = {
        "seed": SEED,
        "independent_histories_per_protocol": PATHS,
        "stage_count": STAGES,
        "first_mark_common_across_protocols": True,
        "frame_controls": frame_controls(),
        "straight_path_lock": lock_certificate(),
        "covariant_path_replay": covariant_path_replay(),
        "fresh_seed_small_beta": fresh_seed_small_beta(),
        "rest_carrier_resource": rest_carrier_resource(),
        "walks": rows,
    }
    options.output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

