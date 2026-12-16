"""Summarize the registered periodic target runs with blocked uncertainties."""

import argparse
import hashlib
import itertools
import json
import re
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


def distances(length):
    return ([(r, 0, 0) for r in range(1, length // 2 + 1)]
            + [(1, 1, 0), (1, 1, 1), (2, 1, 0), (2, 2, 0)])


def input_data(path):
    raw = path.read_bytes()
    series = []
    rates = []
    trips = None
    for line in raw.decode().splitlines():
        tag, *values = line.split()
        if tag == "M":
            series.append([float(x) for x in values])
        elif tag == "A":
            rates = [int(x) for x in values]
        elif tag == "R":
            trips = [int(x) for x in values]
    assert trips is not None, f"Incomplete sampler output: {path}"
    return (np.asarray(series), np.asarray(rates).reshape(-1, 2), trips,
            hashlib.sha256(raw).hexdigest())


def stiffness(series, volume):
    force = series[:, :18].reshape(-1, 6, 3).mean(axis=0)
    return force[:, 0] - force[:, 2] + force[:, 1]**2 / volume


def estimate(series, statistic, selection=None):
    """Drop one contiguous block within one start at a time."""
    def evaluate(rows):
        return statistic(rows if selection is None else rows[selection(rows)])

    blocks = np.concatenate([a.reshape(10, len(a) // 10, -1) for a in series])
    center = evaluate(np.concatenate(series))
    omitted = np.array([evaluate(np.delete(blocks, i, axis=0).reshape(-1, blocks.shape[-1]))
                        for i in range(len(blocks))])
    error = np.sqrt((len(blocks) - 1) * np.var(omitted, axis=0))
    return np.asarray(center).tolist(), np.asarray(error).tolist()


def effective_photon(averages, time):
    ratio = averages[2] / averages[1]
    if not (averages[1] > 0 and 0 < ratio < 1):
        return None
    def transfer(m):
        a, b = m * (time / 2 - 2), m * (time / 2 - 1)
        return np.exp(np.logaddexp(a, -a) - np.logaddexp(b, -b)) - ratio

    return float(brentq(transfer, 0., 300.))


def green_function(length, offsets):
    k = np.array(list(itertools.product(range(length), repeat=3))[1:]) * 2 * np.pi / length
    laplacian = 4 * np.sum(np.sin(k / 2)**2, axis=1)
    return np.sum(np.cos(k @ np.asarray(offsets).T) / laplacian[:, None], axis=0) / length**3


def coulomb_readout(series, length, time, selection=None):
    average, error = estimate(series, lambda x: x[:, 28:].mean(axis=0), selection)
    out = {"polyakov_pair_correlators": average, "blocked_correlator_errors": error}
    if np.any(np.asarray(average) <= 0) or np.any(np.asarray(average) < 4 * np.asarray(error)):
        return out
    offsets = distances(length)
    green = green_function(length, offsets)
    radius = np.linalg.norm(offsets, axis=1)
    coulomb = np.column_stack((np.ones(len(green)), -green))
    linear = np.column_stack((np.ones(len(green)), radius))

    def fit(x):
        potential = -np.log(np.maximum(x[:, 28:].mean(axis=0), 1e-15)) / time
        c = np.linalg.lstsq(coulomb, potential, rcond=None)[0]
        l = np.linalg.lstsq(linear, potential, rcond=None)[0]
        return np.r_[c, l, np.linalg.norm(coulomb @ c - potential) / np.sqrt(len(green)),
                     np.linalg.norm(linear @ l - potential) / np.sqrt(len(green))]

    values, errors = estimate(series, fit, selection)
    out["finite_box_fit"] = {"charge_distance_offsets": offsets, "periodic_green_function": green.tolist(),
                             "coulomb_coefficient": values[1], "coulomb_coefficient_block_error": errors[1],
                             "linear_coefficient": values[3], "linear_coefficient_block_error": errors[3],
                             "coulomb_rms_residual": values[4], "linear_rms_residual": values[5]}
    return out


def arm(path, length, time):
    data, counts, trips, digest = input_data(path)
    volume = length**3 * time
    stiffness_mean, stiffness_error = estimate([data], lambda x: stiffness(x, volume).mean())
    helix, helix_error = estimate([data], lambda x: stiffness(x, volume))
    spectrum, spectrum_error = estimate([data], lambda x: x[:, 24:28].mean(axis=0))
    winding = data[:, 18:24]
    info = {"measurements": len(data), "raw_sha256": digest, "stiffness": stiffness_mean,
            "stiffness_block_error": stiffness_error, "orientation_stiffnesses": helix,
            "orientation_stiffness_block_errors": helix_error, "mean_windings": winding.mean(axis=0).tolist(),
            "winding_rms": np.sqrt(np.mean(winding**2, axis=0)).tolist(),
            "fraction_all_windings_within_tenth": float(np.mean(np.max(abs(winding), axis=1) < .1)),
            "swap_acceptances": (counts[:, 0] / counts[:, 1]).tolist(),
            "completed_replica_round_trips": sum(trips), "magnetic_correlators": spectrum,
            "magnetic_correlator_block_errors": spectrum_error,
            "effective_lattice_photon_gap": effective_photon(spectrum, time)}
    info.update(coulomb_readout([data], length, time))
    return info, data


def compare(cold, hot, length, time, beta, schedule):
    cx, c = arm(cold, length, time)
    hx, h = arm(hot, length, time)
    difference = abs(cx["stiffness"] - hx["stiffness"])
    error = np.hypot(cx["stiffness_block_error"], hx["stiffness_block_error"])
    compatible = bool(difference <= .03 + 4 * error
                      and abs(cx["fraction_all_windings_within_tenth"]
                              - hx["fraction_all_windings_within_tenth"]) <= .05)
    full_exchange_demonstrated = min(cx["completed_replica_round_trips"],
                                     hx["completed_replica_round_trips"]) > 0
    result = {"spatial_length": length, "temporal_length": time, "beta": beta, "schedule": schedule,
              "free_lattice_photon_gap": float(2 * np.arcsinh(np.sin(np.pi / length))),
              "monopole_free_nonzero_winding_probability_upper_bound": winding_bound(length, time, beta),
              "hot_cold_stiffness_difference": difference, "hot_cold_agree_at_registered_observables": compatible,
              "both_starts_demonstrate_full_ladder_round_trips": full_exchange_demonstrated,
              "cold": cx, "hot": hx}
    if compatible:
        # Conditional comparison. Confirmed equilibrium also requires mixing evidence.
        mean, uncertainty = estimate([c, h], lambda x: stiffness(x, length**3 * time).mean())
        magnetic, magnetic_error = estimate([c, h], lambda x: x[:, 24:28].mean(axis=0))
        combined = {"stiffness": mean, "stiffness_block_error": uncertainty,
                    "magnetic_correlators": magnetic, "magnetic_correlator_block_errors": magnetic_error,
                    "effective_lattice_photon_gap": effective_photon(magnetic, time)}
        combined.update(coulomb_readout([c, h], length, time))
        result["compatible_start_combination"] = combined
    if beta > 1:
        result["conditional_near_zero_mean_windings"] = [
            conditional_readout(x, length, time) for x in (c, h)]
    return result


def conditional_readout(series, length, time):
    def neutral(rows):
        return np.max(abs(rows[:, 18:24]), axis=1) < .1

    support = int(np.sum(neutral(series)))
    if support < 50:
        return {"accepted_measurements": support}
    magnetic, errors = estimate([series], lambda x: x[:, 24:28].mean(axis=0), neutral)
    h, h_error = estimate([series], lambda x: stiffness(x, length**3 * time).mean(), neutral)
    result = {"accepted_measurements": support, "stiffness": h, "stiffness_block_error": h_error,
              "magnetic_correlators": magnetic, "magnetic_block_errors": errors,
              "effective_lattice_photon_gap": effective_photon(magnetic, time)}
    result.update(coulomb_readout([series], length, time, neutral))
    return result


def winding_bound(length, time, beta):
    volume = length**3 * time
    extents = (length, length, length, time)
    exponent = np.array([2 * np.pi**2 * beta * volume / (a * b)**2
                         for a, b in itertools.combinations(extents, 2)])
    integers = np.arange(1, 17)
    terms = np.exp(-exponent[:, None] * integers**2)
    # Majorize the remaining tails by a geometric series starting at 17.
    tail = np.exp(-exponent * 17**2) / (-np.expm1(-exponent * 35))
    return min(1., float(np.expm1(np.log1p(2 * (terms.sum(axis=1) + tail)).sum())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-directory", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    patterns = r"^(open_)?l(\d+)_t(\d+)_b(\d+)_h0\.dat$"
    rows = []
    for path in sorted(args.input_directory.glob("*_h0.dat")):
        match = re.fullmatch(patterns, path.name)
        if not match:
            continue
        mark, length, time, b = match.groups()
        schedule = "open-boundary ladder" if mark else ("stack-defect ladder" if b == "160" else "local")
        partner = path.with_name(path.name.replace("_h0.dat", "_h1.dat"))
        rows.append(compare(path, partner, int(length), int(time), int(b) / 100, schedule))
    args.output.write_text(json.dumps({"finite_group_target": rows}, indent=2) + "\n")


if __name__ == "__main__":
    main()
