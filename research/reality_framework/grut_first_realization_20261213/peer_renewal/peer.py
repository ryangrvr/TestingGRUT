"""Replay peer-calibrated GRUT renewal without supplying a seed clock."""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from replay import boost, lorentz_product, radii, random_directions


SEED = 2026121407
PAIRS = 4096
ADAPTIVE_PAIRS = 256
STAGES = 128
ADAPTIVE_STAGES = 64
CHECKPOINTS = (2, 16, 32, 64, 128)
REVERSE_SPACE = np.array([1.0, -1.0, -1.0, -1.0])


def null_directions(directions):
    return np.column_stack([np.ones(len(directions)), directions])


def direction_of(ray):
    spatial = ray[:, 1:]
    return spatial / np.linalg.norm(spatial, axis=1)[:, None]


def relative_state(frame):
    peers = frame.reshape(-1, 2, 4)[:, ::-1, :].reshape(-1, 4)
    relative = boost(frame, peers * REVERSE_SPACE)
    gamma = np.maximum(lorentz_product(frame, peers), 1)
    beta = np.sqrt(np.maximum(0, 1 - gamma**-2))
    one_minus_beta = gamma**-2 / (1 + beta)
    velocity = relative[:, 1:] / relative[:, :1]
    throttle = np.divide(
        0.5 * np.arccosh(gamma),
        gamma**2 * beta,
        out=np.full(len(frame), 0.5),
        where=beta > 1e-8,
    )
    return peers, gamma, beta, velocity, one_minus_beta, throttle


def biased_proposals(rng, velocity, beta, gamma):
    """Direct stationary copied-flag control in the peer calibration."""
    direction = random_directions(rng, len(velocity))
    tilted = beta > 1e-8
    axes = velocity[tilted] / np.linalg.norm(velocity[tilted], axis=1)[:, None]
    transverse = direction[tilted] - np.sum(direction[tilted] * axes, axis=1)[:, None] * axes
    transverse /= np.linalg.norm(transverse, axis=1)[:, None]
    uniform = rng.random(int(tilted.sum()))
    z = -np.expm1(np.log1p(beta[tilted]) - 2 * uniform * np.arccosh(gamma[tilted])) / beta[tilted]
    z = np.clip(z, -1, 1)
    direction[tilted] = z[:, None] * axes + np.sqrt(1 - z**2)[:, None] * transverse
    return direction


def finite_renewal(rng, labels, velocity, ticks, probes, throttle):
    """Simulate each exact qualifier clock through geometric holding waits."""
    chosen = labels.copy()
    remaining = ticks.copy()
    refreshed = np.zeros(len(labels), dtype=bool)
    pending = np.arange(len(labels))
    while pending.size:
        negative = (1 - np.einsum("ij,ij->i", velocity[pending], chosen[pending])) / 2
        hazard = negative**probes * throttle[pending]
        assert np.all((0 < hazard) & (hazard < 1))
        waits = np.floor(np.log1p(-rng.random(len(pending))) / np.log1p(-hazard)) + 1
        changed = waits <= remaining[pending]
        pending = pending[changed]
        remaining[pending] -= waits[changed]
        refreshed[pending] = True
        chosen[pending] = random_directions(rng, len(pending))
        pending = pending[remaining[pending] > 0]
    return chosen, refreshed


def stage_budget(protocol, n, gamma, one_minus_beta):
    if protocol == "fixed_two":
        return np.full(len(gamma), 32.0)
    if protocol == "mean_two":
        return np.ceil(8 * gamma**2)
    minimum_hazard = one_minus_beta**2 / 4
    tolerance = 0.1 / ((n + 1) * (n + 2))
    return np.ceil(math.log(tolerance) / np.log1p(-minimum_hazard))


def matched_budget_walk(first, rng):
    """Share both arms' larger adaptive budget at every stage."""
    count = len(first)
    initial = np.concatenate([first, first])
    records = np.column_stack([np.full(len(initial), 2.0), initial])
    directions = initial.copy()
    chain = radii(1.0, ADAPTIVE_STAGES)
    spent = np.zeros(count // 2)
    checkpoints = []
    for n in range(1, ADAPTIVE_STAGES):
        frames = records / chain[n]
        peers, gamma, _, velocity, gap, throttle = relative_state(frames)
        ticks = stage_budget("adaptive_two", n, gamma, gap)
        shared = np.max(ticks.reshape(2, -1, 2), axis=(0, 2))
        per_endpoint = np.repeat(shared, 2)
        assert np.all(per_endpoint < 2**53)
        spent += shared
        local_labels = direction_of(boost(null_directions(directions), peers * REVERSE_SPACE))
        for arm in range(2):
            part = slice(arm * count, (arm + 1) * count)
            factors = np.ones(count) if arm == 0 else throttle[part]
            selected, refreshed = finite_renewal(
                rng, local_labels[part], velocity[part], per_endpoint, 2 - arm, factors
            )
            view = directions[part]
            view[refreshed] = direction_of(boost(null_directions(selected[refreshed]), peers[part][refreshed]))
        rays = null_directions(directions)
        cost = lorentz_product(frames, rays)
        assert np.all(cost > 0)
        records += rays / cost[:, None]

        if n + 1 in CHECKPOINTS:
            pairs = records.reshape(2, -1, 2, 4) / chain[n + 1]
            relative = np.maximum(lorentz_product(pairs[:, :, 0, :], pairs[:, :, 1, :]), 1)
            error = float(np.max(np.abs(lorentz_product(records, records) / chain[n + 1]**2 - 1)))
            assert error < 2e-8
            checkpoints.append({
                "stage": n + 1,
                "mean_shared_ticks_this_stage": float(shared.mean()),
                "max_shared_ticks_this_stage": int(shared.max()),
                "mean_cumulative_carriers_per_pair_in_each_arm": float(4 * spent.mean()),
                "two_probe_median_relative_rapidity": float(np.median(np.arccosh(relative[0]))),
                "copied_median_relative_rapidity": float(np.median(np.arccosh(relative[1]))),
                "two_probe_mean_relative_gamma": float(relative[0].mean()),
                "copied_mean_relative_gamma": float(relative[1].mean()),
            })
    return {"independent_pair_comparisons": count // 2, "stages": ADAPTIVE_STAGES,
            "matched_ticks_per_stage": True, "checkpoints": checkpoints}


def walk(protocol, initial, end, rng):
    samples = len(initial)
    paired = samples // 2
    chain = radii(1.0, end)
    record = np.column_stack([np.full(samples, 2.0), initial])
    directions = initial.copy()
    original = np.ones(samples, dtype=bool)
    results = []
    total_ticks = None
    radius_error = 0.0

    for n in range(1, end):
        frame = record / chain[n]
        peers, gamma, beta, velocity, gap, throttle = relative_state(frame)
        if protocol == "stationary_two":
            directions = direction_of(boost(null_directions(random_directions(rng, samples)), frame))
            refreshed = np.ones(samples, dtype=bool)
        elif protocol == "stationary_copy":
            proposal = biased_proposals(rng, velocity, beta, gamma)
            directions = direction_of(boost(null_directions(proposal), peers))
            refreshed = np.ones(samples, dtype=bool)
        else:
            active = direction_of(boost(null_directions(directions), peers * REVERSE_SPACE))
            ticks = stage_budget(protocol, n, gamma, gap)
            assert np.all((ticks > 0) & (ticks < 2**53))
            copied = protocol == "adaptive_copy"
            if not copied:
                throttle = np.ones(samples)
            selected, refreshed = finite_renewal(rng, active, velocity, ticks, 1 if copied else 2, throttle)
            directions[refreshed] = direction_of(boost(null_directions(selected[refreshed]), peers[refreshed]))
            total_ticks = ticks

        original &= ~refreshed
        increment_rays = null_directions(directions)
        cost = lorentz_product(frame, increment_rays)
        assert np.all(cost > 0)
        record += increment_rays / cost[:, None]
        relative_error = np.max(np.abs(lorentz_product(record, record) / chain[n + 1]**2 - 1))
        radius_error = max(radius_error, float(relative_error))

        if n + 1 in CHECKPOINTS:
            outgoing = record / chain[n + 1]
            pairs = outgoing.reshape(paired, 2, 4)
            gamma_out = np.maximum(lorentz_product(pairs[:, 0, :], pairs[:, 1, :]), 1)
            rapidity = np.arccosh(gamma_out)
            high = np.mean(gamma_out > 1 / math.sqrt(1 - 0.95**2))
            info = {
                "stage": n + 1,
                "mean_relative_gamma": float(gamma_out.mean()),
                "mean_excess_relative_gamma": float((gamma_out - 1).mean()),
                "gamma_mean_standard_error": float(gamma_out.std(ddof=1) / math.sqrt(paired)),
                "median_relative_rapidity": float(np.median(rapidity)),
                "fraction_relative_beta_above_0_95": float(high),
                "neither_first_candidate_replaced_fraction": float(np.mean(np.all(original.reshape(paired, 2), axis=1))),
                "mean_ticks_per_endpoint_this_stage": float(total_ticks.mean()) if total_ticks is not None else None,
                "max_ticks_per_endpoint_this_stage": int(total_ticks.max()) if total_ticks is not None else None,
            }
            results.append(info)
    assert radius_error < 2e-8
    return {"protocol": protocol, "independent_pairs": paired, "stages": end,
            "max_relative_radius_squared_error": radius_error, "checkpoints": results}


def opposite_lock():
    last = 16_384
    chain = radii(1.0, last)
    tau = chain[1:]
    gamma = (tau**2 + tau**-2) / 2
    hazards = (1 + tau**4)**-2
    c = math.sqrt(3) - 1
    first_tail_radius = 1 + c * last
    correction = 1 / (1 - first_tail_radius**-8)
    rows = {}
    for name, budget, tail_upper in [
        ("fixed_two", np.full(len(tau), 32), 64 / (7 * c * first_tail_radius**7)),
        ("mean_two", np.ceil(8 * gamma**2), 18 / (3 * c * first_tail_radius**3)),
    ]:
        log_survival = float(np.sum(2 * budget * np.log1p(-hazards)))
        rows[name] = {
            "stage_one_ticks": int(budget[0]),
            "joint_no_refresh_forever_lower": math.exp(log_survival - tail_upper * correction),
            "joint_no_refresh_forever_upper": math.exp(log_survival),
        }
    return {"product_terms": last, "opposite_first_qualifier_hazard_per_endpoint": float(hazards[0]), **rows}


def conditional_checks():
    beta = 0.8
    z, weight = np.polynomial.legendre.leggauss(96)
    rest = (z - beta) / (1 - beta * z)
    pair_weight = weight / (1 - beta * z)**2
    copied_weight = weight / (1 - beta * z)
    pair_dipole = float(pair_weight @ rest / pair_weight.sum())
    copied_dipole = float(copied_weight @ rest / copied_weight.sum())
    expected = 1 / math.atanh(beta) - 1 / beta
    assert abs(pair_dipole) < 2e-14 and abs(copied_dipole - expected) < 2e-14
    lambda_two = (3 / 4)**32
    lambda_copy_13, lambda_copy_14 = (1 / 2)**13, (1 / 2)**14
    mix = (lambda_two - lambda_copy_14) / (lambda_copy_13 - lambda_copy_14)
    assert 0 < mix < 1
    return {
        "relative_beta": beta,
        "stationary_two_own_frame_dipole_away_from_peer": pair_dipole,
        "stationary_copy_own_frame_dipole_away_from_peer": copied_dipole,
        "rest_frame_matched_persistence_32_ticks": lambda_two,
        "probability_of_13_tick_copy_budget_in_exact_13_14_mix": mix,
        "filter_source_beta": 0.9,
        "mean_raw_carriers_per_pair_with_independent_buffering": 2 / (1 - 0.9),
        "mean_raw_carriers_per_pair_with_simultaneous_two_carrier_trials": 2 / (1 - 0.9)**2,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results.json"))
    args = parser.parse_args()
    initial = random_directions(np.random.default_rng(SEED), PAIRS * 2)
    rows = []
    for i, protocol in enumerate(("stationary_two", "stationary_copy", "fixed_two", "mean_two",
                                  "adaptive_two", "adaptive_copy")):
        length = ADAPTIVE_STAGES if protocol.startswith("adaptive") else STAGES
        source = initial[:2 * ADAPTIVE_PAIRS] if protocol.startswith("adaptive") else initial
        rows.append(walk(protocol, source, length, np.random.default_rng(SEED + i + 1)))
    data = {
        "seed": SEED,
        "matched_initial_directions": True,
        "opposite_ray_certificate": opposite_lock(),
        "conditional_checks": conditional_checks(),
        "walks": rows,
        "shared_budget_followup": matched_budget_walk(initial[:256], np.random.default_rng(SEED + 21)),
    }
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

