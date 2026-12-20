#!/usr/bin/env python3
"""Run the live contact, memory-interface and physical readout comparisons."""

import argparse
import hashlib
import json
from math import cos, factorial, pi, sqrt
import os
from pathlib import Path
import platform

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import scipy
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply

from dynamics import (
    APICES, APEX, JOINED, NATIVE, PAIRS, REGISTERED, SENSOR_TIME, TIME,
    Law, assay, generator, item, matter, max_abs, projectors, start,
)


HERE = Path(__file__).resolve().parent
LAWS = {
    "original": Law(1., 0.),
    "matched_storage_cut": Law(8., 0.),
    "low_exchange": Law(1., 8.),
    "primary": Law(8., 8.),
    "contact_cut": Law(0., 8.),
}
RECORD_LAWS = {
    "sensors": Law(8., 8., records=True, sensors=True),
    "sensor_cut": Law(8., 8., records=True),
}
STATS = {"fermions": -1, "hard_core_bosons": 1}


def on_site_reflection():
    perm = (0, 2, 1, 3, 5, 4)
    s = np.zeros((len(PAIRS), len(PAIRS)))
    for c, (i, j) in enumerate(PAIRS):
        a, b = perm[i], perm[j]
        r = PAIRS.index(tuple(sorted((a, b))))
        s[r, c] = 1. if a < b else -1.
    h = matter(JOINED[0], -1)
    at = np.eye(len(PAIRS))[:, APEX]
    midpoint = np.eye(len(PAIRS))[:, PAIRS.index((1, 2))]
    assert max_abs(s @ h - h @ s) < 1.e-14
    assert np.array_equal(s @ at, at) and np.array_equal(s @ midpoint, -midpoint)
    return {"commutator_max_error": max_abs(s @ h - h @ s), "input_parity": 1, "midpoint_parity": -1}


def moments(operator, signal, final, degree):
    outputs = [signal[final].copy()]
    for _ in range(degree):
        signal = operator @ signal
        outputs.append(signal[final].copy())
    return np.asarray(outputs)


def synthesis_audit():
    m = [matter(JOINED[0], q) for q in STATS.values()]
    outcome = {}
    time = np.linspace(REGISTERED - .1, REGISTERED + .1, 4001)
    curves = []
    g_live = Law(1., 0., addresses=1)
    indices = [item(g_live, g_live.position(branch)) for branch in range(2)]
    live_moments = []
    for i, (key, q) in enumerate(STATS.items()):
        diag, vec = np.linalg.eigh(m[i])
        p = abs(np.exp(-1j * time[:, None] * diag) @ abs(vec[APEX]) ** 2) ** 2
        reference = ((5. + 4. * np.cos(3. * time)) / 9.) ** 2 if q < 0 else ((1. + 2. * np.cos(sqrt(3.) * time)) / 3.) ** 4
        residual = max_abs(p - reference)
        assert residual < 1.e-13
        h = generator(g_live, q)
        initial = start(g_live)
        wave = expm(-1j * REGISTERED * h.toarray()) @ initial
        joined = float(np.sum(abs(wave[len(PAIRS):]) ** 2))
        joint = float(np.sum(abs(wave[indices]) ** 2))
        diag, vec = np.linalg.eigh(h.toarray())
        phase = np.exp(-1j * time[:, None] * diag)
        probs = np.sum(abs((phase * vec[APEX].conj()) @ vec[indices].T) ** 2, axis=1)
        curves.append(probs)
        live_moments.append(moments(h, initial, indices, 7))
        outcome[key] = {
            "fixed_return": float(p[len(p) // 2]), "fixed_return_interval_min": float(p.min()),
            "fixed_return_interval_max": float(p.max()), "fixed_formula_error": residual, "joined": joined,
            "joined_and_apices": joint, "return_given_joined": joint / joined,
        }
    difference = live_moments[1] - live_moments[0]
    assert max_abs(difference[:7]) < 1.e-12
    assert max_abs(difference[7] - 192. / sqrt(2.)) < 1.e-12
    amplitude = 1. / sqrt(2.)
    coefficient = float(2. * amplitude * difference[7].sum() / factorial(7))
    assert abs(coefficient - 8. / 105.) < 1.e-13
    edges = sorted(JOINED[0])
    control = JOINED[0] - {(1, 5)}
    check_times = (.259, REGISTERED, 2.77)
    one = np.eye(len(PAIRS))[:, APEX]
    opened = []
    flux = []
    for t in check_times:
        h1, h2 = [matter(control, q) for q in STATS.values()]
        opened.append(max_abs(abs(expm(-1j * t * h1) @ one) ** 2 - abs(expm(-1j * t * h2) @ one) ** 2))
        flux.append(max_abs(abs(expm(-1j * t * matter(JOINED[0], -1, {(1, 5): -1.})) @ one)**2
                            - abs(expm(-1j * t * m[1]) @ one)**2))
    assert max(*opened, *flux) < 1.e-13
    weights = dict(zip(edges, (.83, 1.04, .94, 1.12, 1.16, .77), strict=True))
    phi = .37
    weights[(1, 5)] *= np.exp(1j * phi)
    energies = .11 * ((np.arange(len(PAIRS)) % 5) - 2)
    one = np.eye(len(PAIRS))[:, APEX]
    arrays = [moments(matter(JOINED[0], q, weights, energies), one, [APEX], 6) for q in STATS.values()]
    d = arrays[1] - arrays[0]
    expected = 72. * cos(phi) * np.prod([abs(x) for x in weights.values()])
    assert max_abs(d[:6]) < 1.e-12 and abs(d[6, 0] - expected) < 1.e-11
    if not (min(curves[0] - curves[1]) < 0. < max(curves[0] - curves[1])):
        raise AssertionError("Inherited live contrast did not change sign")
    return {
        "fixed_and_live_probabilities": outcome,
        "minimum_live_contrast": float(np.min(curves[0] - curves[1])),
        "maximum_live_contrast": float(np.max(curves[0] - curves[1])),
        "zero_flux_open_control_error": max(opened), "twisted_flux_match_error": max(flux),
        "live_moment_seven_boost": difference[7].tolist(), "live_contrast_t8_coefficient": coefficient,
        "weighted_fixed_moment_six_actual": float(d[6, 0].real), "weighted_fixed_moment_six_predicted": float(expected),
        "reflection_selection_rule": on_site_reflection(),
    }


def closure_histories(law):
    h = generator(law, -1)
    t0 = .30
    span = pi / (2. * law.kappa)
    once = expm_multiply(-1j * t0 * h, start(law), traceA=-1j * t0 * h.diagonal().sum())
    histories = {}
    masses = []
    for depth in (1, 4):
        initial = start(law, law.position(0, depth))
        address = item(law, law.position(0, depth))
        probability = float(abs(once[address]) ** 2)
        assert probability > 1.e-7
        energy = float((initial @ (h @ initial)).real)
        variance = float(np.linalg.norm(h @ initial) ** 2 - energy ** 2)
        vector = expm_multiply(-1j * span * h, initial, traceA=-1j * span * h.diagonal().sum())
        p = float(np.sum(abs(vector[:len(PAIRS)]) ** 2))
        masses.append(p)
        powers = moments(h, initial, np.arange(len(PAIRS)), depth + 1)
        assert max_abs(powers[:-1]) == 0.
        coefficient = float(np.sum(abs(powers[-1] / factorial(depth + 1)) ** 2))
        expected = law.g ** 2 * law.kappa ** (2 * depth) / (2. * factorial(depth + 1) ** 2)
        assert abs(coefficient - expected) <= 1.e-12 * max(1., expected)
        histories[str(depth)] = {"conditioning_probability": probability, "mean_energy": energy,
                                 "energy_variance": variance, "later_unjoined_probability": p,
                                 "short_time_power": 2 * (depth + 1), "short_time_coefficient": coefficient}
    assert abs(histories["1"]["energy_variance"] - histories["4"]["energy_variance"]) < 1.e-12
    gap = abs(masses[0] - masses[1])
    return {"branch_time": t0, "continuation_time": span, "histories": histories,
            "matched_state_output_gap": gap, "any_single_graph_matter_prediction_worst_error_at_least": gap / 2.}


def interval_bound(values, rate, time):
    allowance = rate * (time[1] - time[0]) / 2. + 1.e-9
    return {"sample_minimum": float(min(values)), "sample_maximum": float(max(values)), "interval_allowance": allowance,
            "adjusted_minimum": float(min(values) - allowance)}


def get(arms, name, species, key):
    row = arms[name][species]
    return np.asarray(row["probabilities"][key]), row["variation_rates"][key]


def reports(arms, records):
    results = {}
    for name in LAWS:
        k = "away_record_and_apices" if LAWS[name].kappa else "joined_and_apices"
        f, df = get(arms, name, "fermions", k)
        b, db = get(arms, name, "hard_core_bosons", k)
        results[name] = {"joint_effect": k, "gap": interval_bound(f - b, df + db, TIME),
                         "central_joint": {"fermions": float(f[len(f) // 2]), "hard_core_bosons": float(b[len(b) // 2])},
                         "central_joined": {s: float(get(arms, name, s, "joined")[0][len(f) // 2]) for s in STATS},
                         "away": {s: interval_bound(*get(arms, name, s, "away_record"), TIME) for s in STATS}}
    ready = {s: interval_bound(*get(records, "sensors", s, "physical_record_ready"), SENSOR_TIME) for s in STATS}
    key = "measured_11_and_actual_apices"
    f, df = get(records, "sensors", "fermions", key)
    b, db = get(records, "sensors", "hard_core_bosons", key)
    joint = {s: interval_bound(*get(records, "sensors", s, key), SENSOR_TIME) for s in STATS}
    gap = interval_bound(f - b, df + db, SENSOR_TIME)
    for s in STATS:
        assert max_abs(get(records, "sensor_cut", s, "ready_record_11")[0]) == 0.
        assert max_abs(get(arms, "contact_cut", s, "joined")[0]) == 0.
    p = results["primary"]
    primary_pass = min(v["adjusted_minimum"] for v in p["away"].values()) >= .8 and p["gap"]["adjusted_minimum"] >= .4
    record_pass = (
        min(v["adjusted_minimum"] for v in ready.values()) >= .6
        and joint["fermions"]["adjusted_minimum"] >= .15
        and gap["adjusted_minimum"] >= .1
    )
    return {"storage_comparisons": results, "storage_gate_pass": primary_pass,
            "readout": {"ready": ready, "contemporaneous_affirmative_joint": joint, "gap": gap, "pass": record_pass}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "data")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    independent = synthesis_audit()
    history = closure_histories(LAWS["primary"])
    arm, sensors = {}, {}
    for law_group, out, t in ((LAWS, arm, TIME), (RECORD_LAWS, sensors, SENSOR_TIME)):
        for name, law in law_group.items():
            out[name] = {}
            for key, sign in STATS.items():
                out[name][key] = assay(law, sign, t)
                print(name, key, flush=True)
    decision = reports(arm, sensors)
    common = {"spec_sha256": hashlib.sha256((HERE / "TEST_SPEC.md").read_bytes()).hexdigest(),
              "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}
    for name, data in (("results", {"audit": independent, "closure_histories": history, **decision}),
                       ("storage", {"times": TIME.tolist(), "trajectories": arm}),
                       ("sensors", {"times": SENSOR_TIME.tolist(), "trajectories": sensors})):
        (args.output / (name + ".json")).write_text(json.dumps(common | data, indent=2, sort_keys=True,
                                                               allow_nan=False) + "\n")
    print(json.dumps(decision, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
