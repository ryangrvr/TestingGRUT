"""Magnetic pressure in the split law, the unified determinant and a matched ruler."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigvals, expm
from scipy.optimize import minimize_scalar


ETA = np.diag([-1., 1., 1., 1.])


def wedge(a, b):
    return np.outer(a, b) - np.outer(b, a)


def two_form(electric, magnetic):
    field = np.zeros((4, 4))
    field[0, 1:] = electric
    field[1:, 0] = -np.asarray(electric)
    field[2, 3], field[3, 1], field[1, 2] = magnetic
    field[3, 2], field[1, 3], field[2, 1] = -np.asarray(magnetic)
    return field


def normal_frame(metric):
    values, axes = np.linalg.eigh(metric)
    assert values[0] < 0 < values[1]
    return axes / np.sqrt(abs(values))


def null_cone_excess(metric, reference, directions):
    rays = np.vstack((np.ones(len(directions)), directions.T))
    coordinates = normal_frame(metric) @ rays
    return float(np.max(np.sum(coordinates * (reference @ coordinates), axis=0)
                        / np.sum(coordinates**2, axis=0)))


def normalized_ruler(field, dimensionless_record_jets, u):
    """Kept electromagnetic shear and a congruence for derivative loading."""
    up = ETA @ field @ ETA
    stress = up @ ETA @ up.T - .25 * ETA * np.sum(up * field)
    shear = u * stress @ ETA
    invariant = max(0., float(np.trace(shear @ shear)/4))
    base = (np.sqrt(1 + invariant) * np.eye(4) - shear) @ ETA
    load = ETA @ dimensionless_record_jets @ dimensionless_record_jets.T
    transport = expm(-load/2)
    return transport @ base @ transport.T


def symbol_replay():
    rng = np.random.default_rng(8335)
    rows = []
    for kind in ("parallel", "crossed-null", "pure-magnetic"):
        for test in range(24):
            jets = rng.normal(size=(4, 4), scale=.18)
            h = ETA + jets @ jets.T
            inv_frame = np.linalg.inv(normal_frame(h))
            b = float(np.geomspace(.2, 20., 24)[test])
            if kind == "parallel":
                e_axis, b_axis = [.83, 0, 0], [b, 0, 0]
            elif kind == "crossed-null":
                e_axis, b_axis = [b, 0, 0], [0, b, 0]
            else:
                e_axis, b_axis = [0, 0, 0], [0, 0, b]
            f = inv_frame.T @ two_form(e_axis, b_axis) @ inv_frame
            k, y, good = rng.normal(size=(3, 4))
            tangent = np.linalg.solve(h, jets @ y)
            normal = y @ y - tangent @ h @ tangent
            potential = good + tangent @ f
            matrix = h + f
            weight = np.sqrt(-np.linalg.det(matrix))
            inverse = np.linalg.inv(matrix)
            symmetric = (inverse + inverse.T) / 2
            predicted = -weight * ((k @ symmetric @ k) * (normal + good @ symmetric @ good)
                                   - (k @ symmetric @ good)**2)

            def density(s):
                v = jets + s * np.outer(k, y)
                return -np.sqrt(-np.linalg.det(ETA + v @ v.T + f + s * wedge(k, potential)))

            def central(step):
                return (density(step) + density(-step) + 2*weight) / step**2

            step = 1e-3 / max(1., np.linalg.norm(potential)/3)
            error = abs(predicted - (4*central(step/2) - central(step))/3) / max(1., abs(predicted))
            direction = rng.normal(size=(32, 3))
            direction /= np.linalg.norm(direction, axis=1)[:, None]
            open_metric = h - f @ np.linalg.solve(h, f)
            front = null_cone_excess(open_metric, ETA, direction)
            assert normal > 0 and symmetric[0, 0] < 0 and front < 1e-8 and error < 4e-5
            rows.append({"configuration": kind, "magnetic_in_determinant_units": b,
                         "second_variation_relative_error": float(error),
                         "reference_cone_excess": front})
    return rows


def shield_replay():
    rng = np.random.default_rng(7514)
    rows = []
    for b in (.3, 1., 3., 10., 30.):
        for kind in ("parallel", "crossed-null"):
            if kind == "parallel":
                e, m = np.array([0., 0., .74]), np.array([0., 0., b])
            else:
                e, m = np.array([b, 0., 0.]), np.array([0., b, 0.])
            field = two_form(e, m)
            det = 1 + m @ m - e @ e - (e @ m)**2
            u = det**-.5
            expected = np.sqrt(det) * np.linalg.inv(ETA - field @ ETA @ field)
            stationary = normalized_ruler(field, np.zeros((4, 2)), u)
            error = np.max(abs(expected - stationary)) / np.max(abs(expected))
            assert error < 3e-9
            varied = normalized_ruler(field, rng.normal(size=(4, 2), scale=.6), .53)
            direction = rng.normal(size=(32, 3))
            direction /= np.linalg.norm(direction, axis=1)[:, None]
            front = null_cone_excess(np.linalg.inv(varied), ETA, direction)
            assert varied[0, 0] < 0 and front < 1e-9
            rows.append({"configuration": kind, "B_over_b": b, "stationary_relative_difference": float(error),
                         "moving_ruler_cone_excess": front})
    return rows


def density(d, b, r, chi):
    u = np.exp(r)
    tension = (u + (1 + chi**2)/u) / 2
    w = np.cross(d, b)
    return np.sqrt(tension**2 + tension*(np.sum((d-chi*b)**2)/u + u*np.sum(b**2)) + w @ w)


def removable_static_energy():
    rows = []
    rng = np.random.default_rng(19801)
    for magnitude in (1., 10., 1000.):
        for _ in range(6):
            d, b = magnitude * rng.normal(size=(2, 3))
            gram = np.stack((d, b)) @ np.stack((d, b)).T
            metric = np.eye(2) + 2*gram
            response = np.sqrt(np.linalg.det(metric)) * np.linalg.inv(metric)
            roots, basis = np.linalg.eigh(response)
            midpoint = (basis * np.sqrt(roots)) @ basis.T
            u = 1 / midpoint[0, 0]
            chi = -u*midpoint[0, 1]
            observed = density(d, b, np.log(u), chi)
            expected = (1 + np.sqrt(1 + 2*(d@d + b@b) + 4*np.cross(d, b)@np.cross(d, b))) / 2
            relative = abs(observed - expected) / expected
            assert relative < 1e-9
            rows.append({"relative_energy_error": float(relative), "absolute_flux_scale": magnitude})
    return rows


def impulse_poles():
    # Set b=I=1 and use B equal to the rematched static Born-Infeld scale.
    b = 1 / np.sqrt(2)
    k = 1.
    p = np.sqrt(1 + 2*b*b)
    u = p**-.5
    energy = (1+p)/2
    mass = np.sqrt(p)
    r = np.log(u)
    free_kinetic = 1/mass
    gradient = mass * k*k/p
    symplectic = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])
    # A, material mode, D, material momentum.
    radial = np.diag([k*k/p**2, p/energy + gradient, p, free_kinetic])
    radial[0, 1] = radial[1, 0] = b*k/(p*energy)
    angular = np.diag([k*k/p, energy + gradient, 1., free_kinetic])
    angular[1, 2] = angular[2, 1] = -b*u

    def evaluate(z, pol):
        a, q, d, mom = z
        if pol == 0:
            base = density(np.array([0., d, 0.]), np.array([0., 0., b+k*a]), r+q, 0.)
        else:
            base = density(np.array([0., 0., d]), np.array([0., k*a, b]), r, q*u)
        return base + .5*free_kinetic*mom*mom + .5*gradient*q*q

    direct = []
    for pol, exact in enumerate((radial, angular)):
        step = 1e-4
        vectors = step*np.eye(4)
        hessian = np.zeros((4, 4))
        center = evaluate(np.zeros(4), pol)
        for i in range(4):
            a = vectors[i]
            hessian[i, i] = (evaluate(a, pol) + evaluate(-a, pol) - 2*center)/step**2
            for j in range(i):
                b_axis = vectors[j]
                mixed = (evaluate(a + b_axis, pol) + evaluate(-a - b_axis, pol)
                         - evaluate(a - b_axis, pol) - evaluate(-a + b_axis, pol))/(4*step**2)
                hessian[i, j] = hessian[j, i] = mixed
        check = np.max(abs(exact - hessian))
        assert check < 2e-7
        spectrum = eigvals(symplectic @ exact)
        assert np.max(abs(spectrum.real)) < 1e-10
        direct.append({"polarization": pol, "frequencies_over_vacuum_gap": sorted(spectrum.imag[spectrum.imag > 0]),
                       "independent_hessian_absolute_error": float(check)})
    return {"b_over_original_b_after_static_rematch": np.sqrt(2),
            "unified_ruler_speed_squared": 1/p, "relaxed_photon_speed_squared": 1/p**2,
            "vacuum_photon_coupling_over_split_law": 1/np.sqrt(2),
            "frequencies": direct}


def unified_expansion(r0, B0, mass=1e6, duration=9.):
    def matter(r, q, field):
        u = np.exp(r)
        t = np.cosh(r)
        e = np.sqrt(t*t + t*u*field**2 + t*q*q)
        et = (2*t*np.sinh(r) + (t+np.sinh(r))*u*field**2 + np.sinh(r)*q*q)/(2*e)
        return t, e, et

    def advance(_time, state):
        r, p, hn, scale = state
        field = B0 * np.exp(-2*scale)
        t, e, derivative = matter(r, p, field)
        ht = ((e - 1)/mass**2 - hn*hn)/(2*hn)
        expansion = 2*hn + ht
        p_parallel = 1 - (t*t+t*np.exp(r)*field**2)/e
        gravity = ((e-1-p_parallel)/2)/(mass*mass)
        return [t*p/e, -expansion*p - derivative, gravity - expansion*hn, hn]

    t, energy0, _ = matter(r0, 0., B0)
    hn0 = np.sqrt((energy0-1)/(3*mass*mass))
    clock = np.linspace(0., duration, 1501)
    evolution = solve_ivp(advance, (0., duration), [r0, 0., hn0, 0.],
                          t_eval=clock, rtol=1e-11, atol=1e-13, max_step=.02, method="DOP853")
    assert evolution.success
    t, energy, _ = matter(evolution.y[0], evolution.y[1], B0*np.exp(-2*evolution.y[3]))
    speed_min = float(np.min((t/energy)**2))
    assert np.all(np.diff(energy) < 2e-10) and speed_min >= energy0**-2
    return {"initial_inclusive_energy": float(energy0), "duration": duration,
            "lowest_sampled_transverse_squared_speed": speed_min,
            "analytic_speed_lower_bound": float(energy0**-2)}


def high_flux_comparison():
    source = Path(__file__).resolve().parents[1]/"live_closure"
    sys.path.insert(0, str(source))
    from saturated_record import expanding_case, critical_energy, lower_turning_point, constitutive

    f = 5.
    initial_excess = 1.25 * (critical_energy(f, True) - np.hypot(1., f))
    initial_r = lower_turning_point(f, initial_excess)
    split = expanding_case("original stored high-flux release", True, f, initial_r, 0., 1e6, 9.)
    # On the unloaded-ruler branch this reads the same saturated material trajectory.
    h0 = np.sqrt((split["initial_energy_including_tension"]-1)/(3*1e12))

    def evolve(_time, state):
        r, p, h, log_a = state
        field = f*np.exp(-2*log_a)
        e, u, tension, gradient, speed, _, _, _ = constitutive((r, p, 0.), field, True)
        hz = ((e-1)/1e12 - h*h)/(2*h)
        theta = 2*h+hz
        return [speed, -theta*p-gradient-u, ((e-u+tension-2)/2 + u)/1e12-theta*h, h]

    solution = solve_ivp(evolve, (0., 9.), [initial_r, 0., h0, 0.],
                         t_eval=np.linspace(0., 9., 2001), rtol=1e-11, atol=1e-13, max_step=.03,
                         method="DOP853")
    assert solution.success
    r, p, _, space = solution.y
    f_t = f*np.exp(-2*space)
    _, raw, _, _, v, _, _, _ = constitutive((r, p, 0.), f_t, True)
    shield_speed = np.exp(-v*v - 2*np.arcsinh(raw))
    direct = unified_expansion(initial_r, f)
    assert np.min(shield_speed) > 0
    return {"split_calibrated_action": split, "unified_determinant": direct,
            "same_split_trajectory_alternative_unloaded_ruler_minimum_squared_speed": float(min(shield_speed)),
            "alternative_finite_spatial_ruler_load_has_record_squared_speed": {"Z_gradient_over_b": 1.2, "squared_speed": -0.44}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    results = {"simultaneous_symbol": symbol_replay(), "matched_ruler_checks": shield_replay(),
               "all_flux_static_rematch": removable_static_energy(),
               "calibrated_impulse": impulse_poles(), "high_flux_release": high_flux_comparison()}
    args.output.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
