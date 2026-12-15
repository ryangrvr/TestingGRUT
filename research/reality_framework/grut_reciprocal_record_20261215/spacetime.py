"""Couple the reciprocal-record action to a homogeneous dynamical Einstein metric."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


MASSES = (2., 5., 10., 30.)
READOUTS = np.array([0., .25, .5, .75, 1.])
# b = I = conserved coordinate magnetic flux = 1
FIELD_START = 1.
R_START = -.5*math.log1p(FIELD_START**2)


def stress(log_perp, r, velocity, instant):
    magnetic = FIELD_START*math.exp(-2*log_perp)
    if instant:
        r = -.5*math.log1p(magnetic**2)
        velocity = 0.
    u = math.exp(r)
    mb = .5*u*magnetic**2
    potential = .5*(u+1/u-2)
    kinetic = .5*velocity**2
    density = mb+kinetic+potential
    perpendicular = mb+kinetic-potential
    parallel = -mb+kinetic-potential
    return density, perpendicular, parallel, mb, magnetic, r


def initial(mass, directional):
    density, *_ = stress(0., R_START, 0., False)
    mean = math.sqrt(density/3)/mass
    return np.array([0., 0., 0., mean, mean if directional else 0., R_START, 0.])


def from_directional(state):
    t, p, q, hp, hq, r, v = state
    return np.array([t, p, q, (2*hp+hq)/3, hp-hq, r, v])


def evolve(mass, instant, directional, strict=True):
    def equation(_, state):
        t, x, z, h, s, r, v = from_directional(state) if directional else state
        density, pressure_x, pressure_z, mb, _, _ = stress(x, r, v, instant)
        hx, hz = h+s/3, h-2*s/3
        if directional:
            pressure_trace = 2*pressure_x+pressure_z
            dh = (density+2*pressure_x-pressure_trace)/(2*mass**2)-3*h*hx
            ds = (density+2*pressure_z-pressure_trace)/(2*mass**2)-3*h*hz
        else:
            dh = -(density+(2*pressure_x+pressure_z)/3)/(2*mass**2)-s*s/3
            ds = (pressure_x-pressure_z)/mass**2-3*h*s
        dr = 0. if instant else v
        dv = 0. if instant else -3*h*v-mb-.5*(math.exp(r)-math.exp(-r))
        assert h > 0
        return np.array([1., hx, hz, dh, ds, dr, dv])/h

    tolerance = ([1e-12, 3e-15, .005] if strict else [1e-10, 3e-13, .01])
    sol = solve_ivp(
        equation, (0., 1.), initial(mass, directional), method="DOP853",
        rtol=tolerance[0], atol=tolerance[1], max_step=tolerance[2], dense_output=True,
    )
    assert sol.success
    return sol.sol, equation


def diagnostics(mass, instant, state, expansion):
    t, x, z, h, s, r, v = state
    density, px, pz, mb, magnetic, r = stress(x, r, v, instant)
    u = math.exp(r)
    hx, hz = h+s/3, h-2*s/3
    defect = (mass**2*(hx*hx+2*hx*hz)-density)/density
    px_ratio = (1-px)/(1+density)
    pz_ratio = (1-pz)/(1+density)
    r_opt = -.5*math.log1p(magnetic**2)
    return {
        "mean_efolds": float(expansion),
        "elapsed_proper_time": float(t),
        "transverse_log_size": float(x), "axial_log_size": float(z),
        "log_size_ratio": float(x-z),
        "H_mean": float(h), "H_transverse_minus_axial": float(s),
        "record_r": r, "record_lag_from_instantaneous": r-r_opt,
        "magnetic_field": magnetic,
        "magnetic_energy": mb,
        "ruler_squared_speed_transverse": px_ratio,
        "ruler_squared_speed_axial": pz_ratio,
        "normalized_einstein_constraint": float(defect),
        "volume_ledger_error": float((2*x+z)/3-expansion),
    }


def compare(mass):
    live, _ = evolve(mass, False, False)
    independent, _ = evolve(mass, False, True)
    refined, _ = evolve(mass, False, False, strict=False)
    instant, _ = evolve(mass, True, False)
    signs = np.linspace(0, 1, 129)
    trace = [diagnostics(mass, False, live(n), n) for n in signs]
    constraints = max(abs(x["normalized_einstein_constraint"]) for x in trace)
    volume_error = max(abs(x["volume_ledger_error"]) for x in trace)
    min_cone = min(min(x["ruler_squared_speed_transverse"], x["ruler_squared_speed_axial"]) for x in trace)
    difference = max(np.max(np.abs(from_directional(independent(n))-live(n))) for n in signs)
    basis_difference = max(np.max(np.abs(refined(n)-live(n))) for n in signs)

    # This diagnostic differentiates the independently reconstructed energy trace.
    # It compares to the anisotropic continuity equation in the mean-efold clock.
    conservation_error = 0.
    step = 2.**-16
    for n in signs[1:-1]:
        def density(x):
            z = live(x)
            return stress(z[1], z[5], z[6], False)[0]

        _, x, z, h, s, r, v = live(n)
        density_, _, _, mb, _, _ = stress(x, r, v, False)
        derivative = (-density(n+2*step)+8*density(n+step)-8*density(n-step)+density(n-2*step))/(12*step)
        expected = -(4*(h+s/3)*mb+3*h*v**2)/h
        conservation_error = max(conservation_error, abs(derivative-expected)/density_)
    assert constraints < 2e-9 and volume_error < 2e-10
    assert difference < 1e-8 and conservation_error < 1e-7
    assert min_cone > 0
    rows = []
    for n in READOUTS:
        a, b = diagnostics(mass, False, live(n), n), diagnostics(mass, True, instant(n), n)
        rows.append({
            "live": a, "instantaneous": b,
            "anisotropy_difference": a["log_size_ratio"]-b["log_size_ratio"],
            "proper_time_difference": a["elapsed_proper_time"]-b["elapsed_proper_time"],
        })
    return {
        "einstein_M": mass, "rows": rows,
        "peak_absolute_ruler_lag": max(abs(x["record_lag_from_instantaneous"]) for x in trace),
        "lowest_squared_ruler_speed": min_cone,
        "max_einstein_constraint_defect": constraints,
        "max_energy_continuity_defect": conservation_error,
        "max_volume_ledger_defect": volume_error,
        "max_difference_from_directional_ricci_solver": float(difference),
        "max_difference_when_solver_tolerance_changes": float(basis_difference),
    }


def run():
    examples = []
    for m in MASSES:
        examples.append(compare(m))
    _, p, _, _, _, _ = stress(0., R_START, 0., False)
    boundary = math.sqrt(2*(1-p))
    values = [
        {"initial_record_velocity": v, "ruler_squared_speed_transverse": diagnostics(
            2., False, np.array([0., 0., 0., initial(2., False)[3], 0., R_START, v]), 0.
         )["ruler_squared_speed_transverse"]} for v in (1., 1.3)
    ]
    assert values[0]["ruler_squared_speed_transverse"] > 0 > values[1]["ruler_squared_speed_transverse"]
    return {"geometry": examples, "unit_flux_initial_ruler_velocity_boundary": boundary, "pressure_controls": values}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2) + "\n")


if __name__ == "__main__":
    main()
