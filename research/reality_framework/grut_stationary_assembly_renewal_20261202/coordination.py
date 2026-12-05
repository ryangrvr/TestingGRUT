"""Coherent formation, stock-triggered return, paid renewal and delivered readout."""

from math import acos, acosh, ceil, exp, pi, sinh, sqrt
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.sparse import diags
from scipy.special import jv

from assembly import amplitude_bound, evolve, growth_weight, TOLERANCE


RADII = (16, 32, 64, 128, 256, 512, 1024, 2048)
SCHEDULE = (1.25, 1.30, 1.35)
TRIALS = 24
SEED = 20261202


def delivery_index(radius):
    return 2*radius + 6 + ceil(radius/10)


def path_weights(radius, spin_growth=False, lock=1.):
    weights = np.ones(3*radius + 6)
    if spin_growth:
        weights[:radius] = [growth_weight(radius,i) for i in range(radius)]
    weights[radius] = lock
    return weights


def operator(weights, diagonal=None):
    if diagonal is None:
        diagonal = np.zeros(len(weights) + 1)
    return diags((weights, diagonal, weights), (-1, 0, 1), format="csr")


def half_line_delivery(time, target):
    q = np.arange(1, target+1)
    return float(1 - np.sum((q*jv(q, 2*time)/time)**2))


def diagonal_disorder_evolve(weights, diagonal, time):
    """Chebyshev propagation with a geometric upper bound on the omitted tail."""
    scale = float(2*np.max(np.abs(weights)) + np.max(np.abs(diagonal)))
    z = scale * time
    stop = ceil(z + 16*z**(1/3) + 80.)
    mu = acosh(stop / z)
    remainder = 2*exp(-stop*mu + z*sinh(mu))/(1-exp(-mu))
    assert remainder < 1e-14

    coupling = weights / scale
    onsite = diagonal / scale
    initial = np.zeros(len(diagonal), dtype=float)
    initial[0] = 1.

    def apply(vector):
        moved = onsite * vector
        moved[1:] += coupling*vector[:-1]
        moved[:-1] += coupling*vector[1:]
        return moved

    coeff = jv(np.arange(stop), z)
    previous = initial
    current = apply(previous)
    final = coeff[0]*initial.astype(complex) - 2j*coeff[1]*current
    for n in range(2, stop):
        previous, current = current, 2*apply(current)-previous
        final += 2*(-1j)**(n%4)*coeff[n]*current
    assert abs(np.vdot(final, final).real - 1) < TOLERANCE
    return final


def asymptotic(c):
    threshold = 2.1/(2*c)
    return 2*(acos(threshold) + threshold*sqrt(1-threshold**2))/pi


def uniform_case(radius):
    weights = path_weights(radius)
    h = operator(weights)
    target = delivery_index(radius)
    plans = []
    for c in SCHEDULE:
        t = c*radius
        psi = evolve(h, 0, t)
        probabilities = np.abs(psi)**2
        p = float(probabilities[target:].sum())
        half = half_line_delivery(t, target)
        amp, _ = amplitude_bound(3*radius+6, t, (1.,))
        error = min(1., t*amp)
        assert abs(p-half) <= error+TOLERANCE
        plans.append({"t_over_R": c, "raw_delivered_contrast": p, "half_line": half,
                      "finite_endpoint_error_bound": error, "asymptotic": asymptotic(c),
                      "locked_probability": float(probabilities[radius+1:].sum()),
                      "two_repairs_probability": float(probabilities[2*radius+6:].sum()),
                      "first_readout_probability": float(probabilities[2*radius+7:].sum())})
    return {"R": radius, "observations": plans}


def controls(radius):
    target = delivery_index(radius)
    first = path_weights(radius)
    first[radius] = 0
    second = path_weights(radius)
    second[2*radius] = 0
    cut_probs = [float(np.sum(np.abs(evolve(operator(w),0,1.3*radius)[target:])**2))
                 for w in (first,second)]
    assert max(cut_probs) < TOLERANCE
    rng = np.random.default_rng(5029)
    w = path_weights(radius)
    diagonal = rng.uniform(-.15,.15,len(w)+1)
    fast = diagonal_disorder_evolve(w, diagonal, 1.3*radius)
    reference = evolve(operator(w,diagonal),0,1.3*radius)
    discrepancy = float(np.linalg.norm(fast-reference))
    assert discrepancy < TOLERANCE
    return {"R":radius,"lock_birth_removed":cut_probs[0],"last_return_hop_removed":cut_probs[1],
            "independent_taylor_chebyshev_state_error":discrepancy}


def spin_comparisons():
    rows=[]
    for radius in (64,128,256,512):
        for lock in (1.,1/sqrt(radius)):
            h=operator(path_weights(radius, spin_growth=True, lock=lock))
            p=[]
            for c in (.60,.65,.70):
                t=radius*(pi/2+c)
                psi=evolve(h,0,t)
                p.append(float(np.sum(np.abs(psi[delivery_index(radius):])**2)))
            rows.append({"R":radius,"lock_amplitude":lock,"delivery":p})
    return rows


def disorders():
    rng=np.random.default_rng(SEED)
    rows=[]
    for radius in (128,512,2048):
        w=path_weights(radius)
        for strength in (.05,.15):
            examples=[]
            for _ in range(TRIALS):
                diag=rng.uniform(-strength,strength,len(w)+1)
                psi=diagonal_disorder_evolve(w,diag,1.3*radius)
                examples.append(float(np.sum(np.abs(psi[delivery_index(radius):])**2)))
            rows.append({"R":radius,"amplitude":strength,"trials":examples,
                         "mean":float(np.mean(examples)),"minimum":min(examples),
                         "maximum":max(examples)})
            print(f"detuning R={radius} +/-{strength}: mean={rows[-1]['mean']:.6f}",flush=True)
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    uniform=[uniform_case(r) for r in RADII]
    print("Uniform ladder scenarios complete",flush=True)
    passed=all(score["raw_delivered_contrast"]>=.55 for row in uniform if row["R"]>=128
               for score in row["observations"])
    result={"uniform":uniform,"claimed_finite_gate":passed,
            "asymptotic_gate":asymptotic(1.25)>.60,
            "hostile_zero_link_checks":controls(64),
            "spin_ladder_controls":spin_comparisons(),
            "fixed_detuning_controls":disorders(),
            "detuning_seed":SEED}
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
