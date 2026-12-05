"""Graph-relative release of a physical signal carrying repaired historical identity."""

from math import ceil, exp, pi, sinh
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.sparse import diags, identity, kron
from scipy.special import jv

from assembly import amplitude_bound, evolve, growth_weight, real_symmetric, TOLERANCE


def levels(radius):
    widths = np.r_[1, np.arange(6, radius + 6)]
    offsets = np.r_[0, np.cumsum(widths)[:-1]]
    length = np.repeat(np.arange(radius + 1), widths)
    q = np.arange(len(length)) - offsets[length]
    return length, q, offsets


def generator(radius, guard, *, cut_at=None):
    length, grade, offsets = levels(radius)
    loc = np.arange(len(length))
    growth = (length < radius) & (length + 1 != cut_at)
    k = length[growth]
    rows = loc[growth]
    cols = offsets[k + 1] + grade[growth]
    amps = np.sqrt((k+1)*(radius-k)) / radius
    can_move = (grade < length + 4) & ((length >= guard) | (grade >= 5))
    if cut_at is not None:
        can_move &= grade < cut_at + 4
    step = loc[can_move]
    return real_symmetric(len(length), np.r_[rows, step], np.r_[cols, step+1],
                          np.r_[amps, np.ones(len(step))])


def half_line_release(time):
    n = np.arange(5)
    amplitudes = (n+1) * jv(n+1, 2*time) / time
    return float(1 - np.dot(amplitudes, amplitudes))


def direct_rectangle(radius, s, t):
    count_m = radius - s + 1
    a = np.array([growth_weight(radius, m) for m in range(s, radius)])
    shape = diags((a, a), (-1, 1), shape=(count_m, count_m), format="csr")
    k = s + 5
    lead = diags((np.ones(k-1), np.ones(k-1)), (-1, 1), shape=(k, k), format="csr")
    graph = evolve(shape, count_m-1, t)
    signal = evolve(lead, 0, t)
    return np.outer(graph, signal).ravel()


def mature(radius, time):
    s = ceil(radius/2)
    length, q, offsets = levels(radius)
    h = generator(radius, 1)
    full = evolve(h, offsets[radius], time)
    reference = evolve(generator(radius, 1, cut_at=s), offsets[radius], time)
    box = (length >= s) & (q <= s+4)
    comparison = direct_rectangle(radius, s, time)
    factor_residual = float(np.linalg.norm(reference[box] - comparison))
    assert factor_residual < TOLERANCE and np.linalg.norm(reference[~box]) < TOLERANCE
    grade_bound, _ = amplitude_bound(radius-s, time, ((radius+1)/(2*radius),))
    lead_bound, _ = amplitude_bound(s+4, time, (1.,))
    envelope = time * (growth_weight(radius, s-1)*grade_bound + lead_bound)
    error = float(np.linalg.norm(full-reference))
    assert error <= envelope + TOLERANCE
    released = float(np.sum(np.abs(full[q>=5])**2))
    half = half_line_release(time)
    lower = max(0., half-envelope-time*lead_bound)
    assert released >= lower - TOLERANCE
    return {"R": radius, "time": time, "release_and_pointer_contrast": released,
            "bell_fidelity_tracing_pointer": 1-released/2,
            "half_line_prediction": half, "analytic_release_lower": lower,
            "full_rectangle_state_error": error, "full_rectangle_state_upper": envelope,
            "rectangle_factorization_error": factor_residual}


def blank(radius, guard):
    length, grade, _ = levels(radius)
    h = generator(radius, guard)
    formed = length >= ceil(3*radius/4)
    delivered = grade >= 4 + ceil(radius/10)
    records = []
    for offset in (-pi/24, 0., pi/24):
        time = radius*(pi/2 + offset)
        probabilities = np.abs(evolve(h, 0, time))**2
        records.append({"offset_angle": offset, "time": time,
                        "formed": float(probabilities[formed].sum()),
                        "released": float(probabilities[grade>=5].sum()),
                        "received": float(probabilities[delivered].sum()),
                        "joint": float(probabilities[formed & delivered].sum())})
    return {"R": radius, "physical_guard_depth": guard, "measurements": records}


def direct_pointer_check():
    """Validate the controlled boundary flip in the physical two-color basis."""
    radius = 6
    time = 2.5
    h = generator(radius, 1)
    length, q, _ = levels(radius)
    dimension = len(length)
    identity_pointer = identity(2, format="csr")
    plain = kron(h, identity_pointer, format="csr")
    flip = (q >= 5).astype(int)
    indices = np.arange(2*dimension) ^ np.repeat(flip, 2)
    dressed = plain[indices, :][:, indices].tocsr()
    b0 = evolve(plain, 0, time)
    b1 = evolve(dressed, 0, time)
    def marginal(vector):
        device = vector.reshape(dimension, 2)
        return device.T @ device.conj()
    contrast = float(np.abs(np.linalg.eigvalsh(marginal(b0)-marginal(b1))).sum()/2)
    arrival = float(np.sum(np.abs(b0.reshape(-1,2)[q>=5])**2))
    assert abs(contrast-arrival) < TOLERANCE
    reference_amplitude = (b0+b1)/2
    fidelity = float(np.vdot(reference_amplitude,reference_amplitude).real)
    assert abs(fidelity-(1-arrival/2)) < TOLERANCE
    return {"R": radius, "time": time, "contrast": contrast,
            "release": arrival, "bell_fidelity": fidelity}


def certified_interval():
    r, near = 1024, 50
    far = r/16
    s = ceil(r/2)
    cap = (r+1)/(2*r)
    tested_graph = -(r-s)+2*cap*far*sinh(1.)
    tested_signal = -(s+4)+2*far*sinh(1.)
    assert max(tested_graph, tested_signal) <= -r/3
    correction = 3*r/16*exp(-r/3)
    lower = 1 - 55/near**2 - correction
    assert lower > .97
    return {"R_min": r, "begin": near, "end": "R/16", "release_and_pointer_lower": lower,
            "maximum_finite_comparison_penalty": correction,
            "probability_within_declared_phase_record": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    rounds = [mature(r, r/16) for r in (32, 64, 128, 256)]
    readiness = []
    for radius in (16, 32, 64, 128, 256):
        for guard in (1, 2, 4):
            data = blank(radius, guard)
            readiness.append(data)
            print(radius, guard, [round(a["joint"],5) for a in data["measurements"]], flush=True)
    passed = {str(guard): all(row["joint"] >= .1 for item in readiness
                             if item["R"] >= 32 and item["physical_guard_depth"] == guard
                             for row in item["measurements"])
              for guard in (1,2,4)}
    args.output.write_text(json.dumps({"mature_release": rounds, "blank_release": readiness,
                                       "pointer_replay": direct_pointer_check(),
                                       "growing_mature_certificate": certified_interval(),
                                       "from_blank_window_gate": passed},
                                      indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
