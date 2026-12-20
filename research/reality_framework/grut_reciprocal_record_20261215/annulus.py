"""Recover a curved ruler from a conserved circulating flux and its live record."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq


INNER, OUTER = 1., 2.
IDEAL_CIRCULATION = .6
WIDTH = .8
LOOP_RADII = np.array([1.25, 1.75])


def enclosed_flux(radius, constant):
    return constant*(np.arccosh(radius/constant)-math.acosh(INNER/constant))


TOTAL_FLUX = float(enclosed_flux(OUTER, IDEAL_CIRCULATION))


def ideal(radius, constant):
    potential = .5 * np.log1p(-(constant/radius)**2)
    derivative = constant**2/(radius*(radius**2-constant**2))
    second = -constant**2*(3*radius**2-constant**2)/(radius**2*(radius**2-constant**2)**2)
    return potential, derivative, second


def source(radius, phi, constant):
    return .5*(np.exp(phi)-(1-(constant/radius)**2)*np.exp(-phi))


def solve_coupled(inertia, nodes=97):
    def rhs(x, y, p):
        constant = p[0]
        return np.vstack([y[1], source(x,y[0],constant)/inertia-y[1]/x, constant*np.exp(-y[0])/x])

    def limit(left, right, _p):
        return [left[1],right[1],left[2],right[2]-TOTAL_FLUX]

    grid = np.linspace(INNER, OUTER, nodes)
    guess = np.vstack([*ideal(grid, IDEAL_CIRCULATION)[:2], enclosed_flux(grid, IDEAL_CIRCULATION)])
    sol = solve_bvp(rhs, limit, grid, guess, p=[IDEAL_CIRCULATION], tol=2e-11, max_nodes=22000)
    assert sol.success
    return sol.sol, float(sol.p[0]), len(sol.x)


def independent(inertia):
    x = np.linspace(INNER, OUTER, 82)
    nodes, weights = np.polynomial.legendre.leggauss(96)
    xx = INNER+(nodes+1)*(OUTER-INNER)/2

    def fixed(constant):
        def rhs(r, y):
            return np.vstack([y[1], source(r,y[0],constant)/inertia-y[1]/r])

        def limits(left, right):
            return [left[1],right[1]]

        sol = solve_bvp(rhs, limits, x, np.vstack(ideal(x, constant)[:2]), tol=5e-11, max_nodes=22000)
        assert sol.success
        return sol.sol

    def residual(c):
        val, _ = fixed(c)(xx)
        return float(c*(OUTER-INNER)*(weights @ (np.exp(-val)/xx))/2 - TOTAL_FLUX)

    constant = brentq(residual, .4, .8, xtol=2e-14, rtol=1e-14)
    return fixed(constant), float(constant)


def ruler(radius, phi, prime, second, constant, inertia):
    u = np.exp(phi)
    magnetic = constant/(radius*u)
    bulk = .5*u*magnetic**2
    bulk_prime = -bulk*(2/radius+prime)
    potential = .5*(u+1/u-2)
    potential_prime = .5*(u-1/u)*prime
    stored = .5*inertia*prime**2
    stored_prime = inertia*prime*second
    energy = bulk + potential + stored
    energy_prime = bulk_prime + potential_prime + stored_prime
    pressure_normal = bulk - potential + stored
    pressure_axial = bulk - potential - stored
    pressure_tangent = -energy
    derivative_normal = bulk_prime-potential_prime+stored_prime
    derivative_axial = bulk_prime-potential_prime-stored_prime
    metric_normal = (1+energy)/(1-pressure_normal)
    metric_axial = (1+energy)/(1-pressure_axial)
    connection_axial = (
        .5*np.sqrt(metric_axial/metric_normal)
        * (energy_prime/(1+energy)+derivative_axial/(1-pressure_axial))
    )
    stress_residual = derivative_normal+(pressure_normal-pressure_tangent)/radius
    return connection_axial, stress_residual, metric_normal, metric_axial


def case(inertia):
    if inertia:
        solved, constant, count = solve_coupled(inertia)
        check, alternative = independent(inertia)
        grid = np.linspace(INNER,OUTER,257)
        resolution = max(np.max(np.abs(solved(grid)[:2]-check(grid))), abs(constant-alternative))
        assert resolution < 3e-9
        fields = []
        for r in (LOOP_RADII, grid):
            phi, derivative, _ = solved(r)
            second = source(r,phi,constant)/inertia-derivative/r
            fields.append((r,phi,derivative,second))
    else:
        fields = [(r,*ideal(r,IDEAL_CIRCULATION)) for r in (LOOP_RADII,np.linspace(INNER,OUTER,257))]
        count = None
        resolution = None
        constant = IDEAL_CIRCULATION
    connection, _, radial, axial = ruler(*fields[0],constant,inertia)
    _, residue, all_radial, all_axial = ruler(*fields[1],constant,inertia)
    assert np.max(np.abs(residue)) < 1e-10 and min(np.min(all_radial),np.min(all_axial))>0
    first, last = fields[1][1][[0,-1]]
    return {
        "inertia": inertia, "circulation": constant, "solver_nodes": count,
        "conserved_flux": TOTAL_FLUX,
        "log_record_at_inner_and_outer_wall": [float(first),float(last)],
        "ruler_loop_rotation_radians": float(-WIDTH*(connection[1]-connection[0])),
        "ruler_radial_metric_loop_endpoints": radial.tolist(),
        "ruler_axial_metric_loop_endpoints": axial.tolist(),
        "max_radial_stress_defect": float(np.max(np.abs(residue))),
        "independent_multiplier_and_profile_defect": None if resolution is None else float(resolution),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps({"annular_flux_sector":[case(i) for i in (0., .0025, .01, .04, .16)]},indent=2)+"\n")


if __name__ == "__main__":
    main()
