"""Compare the original and induced-metric record kinetics at matched parameters."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar


ETA = np.diag([-1., 1., 1., 1.])


def critical_energy(flux, saturated):
    """Total material energy including the reference tension, in units of b^2."""
    a = flux**2
    if a >= 2:
        return a / np.sqrt(a - 1)
    if not saturated:
        return 2.
    if a == 0:
        return np.inf
    z = (np.sqrt(4 + 3 * a * a) - 1) / 3
    u = 1 / np.sqrt(z)
    return ((a * a + 1) * u + 2 / u + 1 / u**3) / (2 * a)


def pressure_thresholds():
    rows = []
    for f in (.01, .1, .3, 1., 1.3, np.sqrt(2), 2., 5., 10., 100., 1000.):
        a = f * f
        for saturated in (False, True):
            energy = critical_energy(f, saturated)

            def numerical_gate(r):
                tension = np.cosh(r)
                magnetic = a * np.exp(r) / 2
                pressure_bound = tension**2 / magnetic if saturated else 2 * tension - magnetic
                return magnetic + max(tension, pressure_bound)

            fit = minimize_scalar(numerical_gate, bounds=(-15., 8.), method="bounded",
                                  options={"xatol": 1e-13})
            candidates = [fit.fun]
            if a > 1:
                candidates.append(numerical_gate(-np.log(a - 1) / 2))
            recovered = min(candidates)
            error = abs(energy - recovered) / energy
            assert error < 1e-9
            equilibrium = np.hypot(1., f)
            excess = (1 / ((a - 1) * (energy + equilibrium)) if a >= 2
                      else energy - equilibrium)
            rows.append({"magnetic_flux_over_b": float(f), "saturated": saturated,
                         "total_energy_threshold_over_b_squared": float(energy),
                         "excess_above_stationarity": float(excess),
                         "independent_minimum_relative_error": float(error)})
    return rows


def stationary_expansion():
    """Compare derivative jets, including finite preloaded rulers, around dR=0."""
    rng = np.random.default_rng(15623)
    rows = []
    for flux in (0., .3, 1., 10., 1000.):
        for _ in range(6):
            ruler = rng.normal(scale=.2, size=(4, 2))
            k = rng.normal(size=4)
            yr = np.outer(k, rng.normal(size=2))
            yq = np.outer(k, rng.normal(size=2))
            u = 1 / np.hypot(1., flux)
            tension = (u + 1 / u) / 2
            target = np.diag([1., u**-2])

            def difference_at(eps):
                z = ruler + eps * yr
                q = eps * yq
                h = ETA + z @ z.T
                addition = q @ target @ q.T / tension
                h_volume = np.sqrt(-np.linalg.det(h))
                new = -tension * np.sqrt(-np.linalg.det(h + addition))
                old = -tension * h_volume * (1 + np.trace(np.linalg.solve(h, addition)) / 2)
                return new - old

            q0 = 1e-3 / np.sqrt(max(1., flux))
            second = abs(difference_at(q0) + difference_at(-q0)) / q0**2
            scale = tension * (1 + np.linalg.norm(target) * np.linalg.norm(yq)**2 / tension)
            error = second / scale
            assert error < 1e-3
            rows.append({"flux_over_b": flux, "normalized_second_variation_difference": float(error)})
    return rows


def zero_flux_symbols():
    rng = np.random.default_rng(15627)
    rows = []
    for _ in range(36):
        tension = np.cosh(rng.normal())
        u = np.exp(rng.normal(scale=.2))
        target_root = np.diag([1., 1., tension**-.5, 1 / (u * np.sqrt(tension))])
        z = rng.normal(scale=.2, size=(4, 4)) @ target_root
        v = target_root @ rng.normal(size=4)
        k = rng.normal(size=4)
        g_induced = ETA + z @ z.T
        assert np.linalg.det(g_induced) < 0
        projected = np.linalg.solve(g_induced, z @ v)
        norm = v @ v - projected @ g_induced @ projected
        form = -(tension * np.sqrt(-np.linalg.det(g_induced)) * norm
                 * (k @ np.linalg.solve(g_induced, k)))

        def lagrangian(step):
            displaced = z + step * np.outer(k, v)
            return -tension * np.sqrt(-np.linalg.det(ETA + displaced @ displaced.T))

        base = lagrangian(0.)

        def centered(step):
            return (lagrangian(step) + lagrangian(-step) - 2 * base) / step**2

        numerical = (4 * centered(1e-4) - centered(2e-4)) / 3
        error = abs(numerical - form) / max(1., abs(form))
        assert norm > 0 and error < 3e-6
        rows.append({"positive_normal_metric": float(norm), "symbol_prediction": float(form),
                     "numerical_symbol": float(numerical), "relative_error": float(error)})
    return rows


def constitutive(state, flux, saturated):
    r, p, p_clock = state[:3]
    tension = np.cosh(r)
    magnetic = flux**2 * np.exp(r) / 2
    if saturated:
        record_energy = np.sqrt(tension**2 + tension * p**2 + p_clock**2)
        pressure_tension = tension**2 / record_energy
        d_record_dr = np.sinh(r) * (tension + p**2 / 2) / record_energy
        speed = tension * p / record_energy
        clock_speed = p_clock / record_energy
    else:
        assert p_clock == 0.
        record_energy = tension + p**2 / 2
        pressure_tension = tension - p**2 / 2
        d_record_dr = np.sinh(r)
        speed, clock_speed = p, 0.
    energy = record_energy + magnetic
    perpendicular = (pressure_tension - magnetic) / energy
    parallel = (pressure_tension + magnetic) / energy
    return energy, magnetic, pressure_tension, d_record_dr, speed, clock_speed, perpendicular, parallel


def expanding_case(label, saturated, initial_flux, r0, p_clock0, mass, duration):
    start = [r0, 0., p_clock0, 0., 0., 0., 0.]
    initial_energy = constitutive(start, initial_flux, saturated)[0]
    start[3] = np.sqrt((initial_energy - 1) / (3 * mass**2))

    def read(state):
        return constitutive(state, initial_flux * np.exp(-2 * state[4]), saturated)

    def rhs(_time, state):
        energy, magnetic, pressure_tension, gradient, speed, clock_speed, _, _ = read(state)
        h_perp = state[3]
        h_parallel = ((energy - 1) / mass**2 - h_perp**2) / (2 * h_perp)
        theta = 2 * h_perp + h_parallel
        gravity = ((energy - magnetic + pressure_tension - 2) / 2 + magnetic) / mass**2
        return [speed, -theta * state[1] - gradient - magnetic, -theta * state[2],
                -theta * h_perp + gravity, h_perp, h_parallel, clock_speed]

    def loss(_time, state):
        return read(state)[6]

    loss.direction = -1
    solver = solve_ivp(rhs, (0., duration), start, method="DOP853",
                       rtol=1e-11, atol=1e-13, max_step=.03, dense_output=True, events=loss)
    assert solver.success
    samples = np.linspace(0., duration, 2001)
    states = solver.sol(samples)
    data = np.array([read(q) for q in states.T])
    fluxes = initial_flux * np.exp(-2 * states[4])
    assert np.all(np.diff(data[:, 0]) < 1e-10) and np.min(states[3]) > 0.
    clock = states[2] * np.exp(2 * states[4] + states[5])
    if p_clock0 != 0:
        assert np.max(abs(clock - p_clock0)) < 1e-10
    bound = None
    if initial_flux == 0. and saturated:
        bound = 1. / (initial_energy * initial_energy)
        assert data[:, 6].min() >= bound - 1e-12
    energy_gate = critical_energy(initial_flux, saturated) if initial_flux**2 < 2 else 2.
    crossings = solver.t_events[0]
    return {"case": label, "saturated": saturated, "initial_flux_over_b": initial_flux,
            "final_flux_over_b": float(fluxes[-1]), "mass_over_b_units": mass, "duration": duration,
            "initial_energy_including_tension": float(initial_energy),
            "final_energy_including_tension": float(data[-1, 0]),
            "uniform_expanding_energy_gate": float(energy_gate) if np.isfinite(energy_gate) else None,
            "initial_ruler_speed_squared": float(data[0, 6]),
            "smallest_sampled_perpendicular_ruler_speed_squared": float(data[:, 6].min()),
            "smallest_sampled_parallel_ruler_speed_squared": float(data[:, 7].min()),
            "analytic_zero_flux_speed_squared_bound": bound,
            "first_pressure_crossing": float(crossings[0]) if crossings.size else None,
            "final_clock_reading": float(states[6, -1]),
            "max_clock_charge_error": float(np.max(abs(clock - p_clock0)))}


def lower_turning_point(flux, excess_energy):
    minimum = np.hypot(1., flux)
    return -np.log(minimum) - np.arccosh(1. + excess_energy / minimum)


def trajectories():
    r0 = np.arccosh(3.)
    ordinary = expanding_case("original zero-flux failure", False, 0., r0, 0., 100., 12.)
    saturated = expanding_case("matched zero-flux release", True, 0., r0, 0., 100., 12.)
    clock = expanding_case("zero flux with a live clock", True, 0., r0, .7, 100., 12.)
    below = expanding_case("unit flux inside new invariant domain", True, 1.,
                           lower_turning_point(1., .7), 0., 100., 12.)
    raw_control = expanding_case("unit flux above original domain", False, 1.,
                                 lower_turning_point(1., .7), 0., 100., 12.)
    flux = 5.
    excess = critical_energy(flux, True) - np.hypot(1., flux)
    above = expanding_case("high-flux failure persists", True, flux,
                           lower_turning_point(flux, 1.25 * excess), 0., 1e6, 9.)
    assert abs(ordinary["first_pressure_crossing"] - .8173269316826385) < 1e-8
    assert saturated["first_pressure_crossing"] is None and clock["first_pressure_crossing"] is None
    assert below["first_pressure_crossing"] is None and raw_control["first_pressure_crossing"] is not None
    assert above["first_pressure_crossing"] is not None
    return [ordinary, saturated, clock, below, raw_control, above]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = {"stationary_derivative_jets": stationary_expansion(),
              "zero_flux_principal_forms": zero_flux_symbols(),
              "pressure_thresholds": pressure_thresholds(),
              "expanding_checks": trajectories()}
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
