"""Replay the determinant with a neutral, massive partner for the ruler."""

import argparse
import json
from itertools import permutations
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm, sqrtm
from scipy.optimize import root


SOURCE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SOURCE / "observational_checks"))
from determinant_optics import (
    SCALE_SQUARED, TILT, Cubes, DeterminantOptics, derivative_terms,
    diagonal_readout, ruler_cone_angle, seam,
)
from graph_transport import extract, potential, square, turn
from magnetic_completion import ETA, two_form


def alternating_tensor():
    epsilon = np.zeros((4, 4, 4, 4))
    for order in permutations(range(4)):
        inversions = sum(order[i] > order[j] for i in range(4) for j in range(i+1, 4))
        epsilon[order] = (-1)**inversions
    return epsilon


EPSILON = alternating_tensor()


def equilibrium(field):
    """Find the stationary determinant record directly at fixed F and b=1."""
    electric = field[0, 1:]
    magnetic = field[[2, 3, 1], [3, 1, 2]]
    invariant = magnetic @ magnetic - electric @ electric
    cross = electric @ magnetic
    delta = 1 + 2*invariant - 4*cross**2

    def equation(record):
        r, chi = record
        u = np.exp(r)
        tension = (u + (1+chi**2)/u)/2
        dtension = u-tension
        radicand = tension**2 + tension*u*invariant - u**2*cross**2
        value = np.sqrt(radicand)
        radial = 2*tension*dtension + (dtension+tension)*u*invariant - 2*u**2*cross**2
        angular = (2*tension + u*invariant)*chi/u
        return np.array([radial/(2*value), angular/(2*value)-cross])

    stationary = root(equation, [-.25*np.log1p(2*invariant), 2*cross], tol=1e-11)
    assert np.max(abs(equation(stationary.x))) < 2e-11
    r, chi = stationary.x
    u = np.exp(r)
    tension = (u+(1+chi**2)/u)/2
    open_operator = ETA + np.sqrt(u/tension)*field
    root_det = np.sqrt(-np.linalg.det(open_operator))
    lagrangian = 1-tension*root_det+chi*cross
    assert abs(lagrangian-(1-np.sqrt(delta))/2) < 2e-11
    return tension*root_det*sym_inverse(open_operator), u/tension


def sym_inverse(matrix):
    inverse = np.linalg.inv(matrix)
    return (inverse+inverse.T)/2


def covariant_matching():
    """Check the independent stationary variation and the Hodge identity."""
    cases = [
        ("vacuum", (0, 0, 0), (0, 0, 0)),
        ("magnetic", (0, 0, 0), (0, 0, 5.)),
        ("electric", (0, 0, .55), (0, 0, 0)),
        ("aligned dyonic", (0, 0, .60), (0, 0, .30)),
        ("oblique dyonic", (.13, -.1, .3), (.2, .45, .7)),
        ("crossed", (.4, 0, 0), (0, 0, .7)),
        ("null", (.45, 0, 0), (0, .45, 0)),
        ("near the regular electric edge", (0, 0, .695), (0, 0, .17)),
    ]
    rng = np.random.default_rng(3125)
    result = []
    for label, electric, magnetic in cases:
        initial = two_form(electric, magnetic)
        error = {"stationary_ruler": 0., "hodge_identity": 0., "dressed_ruler": 0.,
                 "open_partner_antisymmetry": 0., "open_partner_contraction": 0.}
        for speed in (0., .25, .70, .91):
            direction = rng.normal(size=3)
            direction /= np.linalg.norm(direction)
            gamma = 1/np.sqrt(1-speed**2)
            boost = np.eye(4)
            boost[0, 0] = gamma
            boost[0, 1:] = boost[1:, 0] = gamma*speed*direction
            boost[1:, 1:] += (gamma-1)*np.outer(direction, direction)
            field = boost @ initial @ boost.T
            old, alpha = equilibrium(field)
            born_infeld = ETA+np.sqrt(2)*field
            delta = -np.linalg.det(born_infeld)
            symmetric = sym_inverse(born_infeld)
            dual = np.einsum("abcd,cd->ab", EPSILON, field)/2
            product = dual.T @ ETA @ dual
            opened = ETA-alpha*field @ ETA @ field
            transfer = np.real_if_close(np.linalg.inv(sqrtm(ETA @ opened)))
            assert np.isrealobj(transfer)
            current = transfer @ dual
            comparisons = {
                "stationary_ruler": (old, (ETA+np.sqrt(delta)*symmetric)/2),
                "hodge_identity": (ETA-2*product, delta*symmetric),
                "dressed_ruler": (old-product, np.sqrt(delta)*(1+np.sqrt(delta))*symmetric/2),
                "open_partner_antisymmetry": (current, -current.T),
                "open_partner_contraction": (current.T @ opened @ current, product),
            }
            for key, (tested, target) in comparisons.items():
                relative = np.linalg.norm(tested-target)/max(1, np.linalg.norm(target))
                error[key] = max(error[key], float(relative))
        assert max(error.values()) < 3e-10, (label, error)
        result.append({"constant_field": label, "frames": 4, "maximum_relative_error": error})
    return result


def ruler_poles(k, electric, magnetic, mass, common_open_cone):
    """Independent first-order Hamiltonian and analytic poles, at k normal to E || B."""
    p = np.sqrt((1+2*magnetic**2)/(1-2*electric**2))
    a, c = (1+p)/2, (1+1/p)/2
    field_time = (electric**2+magnetic**2)/(magnetic**2+p*electric**2)
    time_factor = field_time if common_open_cone else 1.
    partner_speed_squared = 1/p if common_open_cone else 1.
    gap = mass*np.sqrt(time_factor)
    d = gap**2+partner_speed_squared*k*k
    delta = d-c/a*k*k+gap**2*magnetic**2/a
    split = np.hypot(delta, 2*gap*k*np.sqrt((magnetic**2*c/a+electric**2)/a))
    upper = (d+c/a*k*k+gap**2*magnetic**2/a+split)/2
    lower = k*k*(d*c-gap**2*electric**2)/(a*upper)
    high_weight = (upper-d)/(upper-lower)

    # Coordinates are the ruler, the magnetic-mixed vector component and the
    # electric-mixed vector component. Relative sin/cos phases absorb the i*k.
    hessian = np.diag([c*k*k, d, d, 1/a, 1., 1.])
    hessian[1, 1] += (gap*magnetic)**2/a
    hessian[1, 3] = hessian[3, 1] = -gap*magnetic/a
    hessian[0, 2] = hessian[2, 0] = -gap*electric*k
    symplectic = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
    generator = symplectic @ hessian
    numeric = np.linalg.eigvals(generator)
    measured = np.sort(numeric.imag[numeric.imag>0])**2
    expected = np.sort([lower, upper, d])
    pole_error = np.max(abs(expected-measured)/expected)
    assert np.min(np.linalg.eigvalsh(hessian)) > 0
    assert np.max(abs(numeric.real)) < 1e-9 and pole_error < 5e-9
    times = np.linspace(0., 6., 37)/(1+k)
    predicted = (1-high_weight)*np.sin(np.sqrt(lower)*times)/np.sqrt(lower)
    predicted += high_weight*np.sin(np.sqrt(upper)*times)/np.sqrt(upper)
    replay = a*np.array([expm(t*generator)[0, 3] for t in times])
    impulse_error = np.max(abs(predicted-replay))
    assert impulse_error < 2e-11
    return {
        "k_over_mass": k/mass, "frequencies_over_mass": (np.sqrt([lower, upper])/mass).tolist(),
        "speed_squared": float(lower/k**2), "upper_branch_speed_squared": float(upper/k**2),
        "upper_ruler_impulse_weight": float(high_weight), "relaxed_speed_squared": float(p**-2),
        "ruler_principal_speed_squared": float(1/p),
        "partner_principal_speed_squared": float(partner_speed_squared),
        "largest_relative_squared_pole_error": float(pole_error),
        "impulse_error": float(impulse_error),
    }


def homogeneous_replay():
    mass = 1.  # Benchmark: m_Y / Omega = 1.
    cases = {"unit_magnetic": (0., 1/np.sqrt(2)), "electric": (.65, 0.),
             "near_edge_dyonic": (.695, 3.), "large_magnetic": (0., 12.)}
    data = {}
    for label, (electric, magnetic) in cases.items():
        data[label] = {}
        for name, same_cone in (("reference_metric_partner", False), ("open_metric_partner", True)):
            rows = [ruler_poles(k, electric, magnetic, mass, same_cone)
                    for k in (.0001, .01, .1, 1., 8., 128., 2048.)]
            soft, stiff = rows[0], rows[-1]
            assert abs(soft["speed_squared"]-soft["relaxed_speed_squared"]) < 5e-8
            assert abs(stiff["speed_squared"]-stiff["ruler_principal_speed_squared"]) < .001
            assert abs(stiff["upper_branch_speed_squared"]-stiff["partner_principal_speed_squared"]) < .001
            data[label][name] = rows
    return data


def loaded_stiffness():
    """Check a homogeneous space-like vector at a zero-velocity turning point."""
    rows = []
    step = 2e-4
    for s in (0., .25, .99, 1., 1.01, 2., 4.):
        vector = np.sqrt(s)*np.array([0., 0., 0., 1.])
        row = {"mass_squared_vector_squared_over_b_squared": s}
        for name, potential_energy, screened, longitudinal in (
            ("quadratic", lambda t: t/2, s, 1.),
            ("square_root", lambda t: np.sqrt(1+t)-1, s/np.sqrt(1+s), 1/(1+s)),
            ("exponential", lambda t: -np.expm1(-t/2), s*np.exp(-s/2), 1-s),
        ):
            def lagrangian(electric, magnetic):
                field = two_form(np.array([0., 0., electric]), np.array([0., magnetic, 0.]))
                opened = ETA-field @ ETA @ field
                local_norm = vector @ np.linalg.solve(opened, vector)
                return 1-np.sqrt(-np.linalg.det(ETA+field))-potential_energy(local_norm)

            base = lagrangian(0., 0.)
            electric = (lagrangian(step, 0.)+lagrangian(-step, 0.)-2*base)/step**2
            magnetic = -(lagrangian(0., step)+lagrangian(0., -step)-2*base)/step**2
            assert max(abs(electric-1+screened), abs(magnetic-1+screened)) < 5e-7
            row[name] = {"electric_kinetic": float(electric), "magnetic_stiffness": float(magnetic),
                         "analytic_electric_and_magnetic_coefficient": float(1-screened),
                         "longitudinal_vector_speed_squared": float(longitudinal)}
        rows.append(row)
    return rows


def dressed_stencil(grid, field):
    field_squared = np.sum(field**2, axis=0)
    u, tension, load, det_root, _, _ = derivative_terms(
        np.log(grid.local_u[grid.vertices]), field_squared)
    transverse = tension/(tension+u*load)
    parallel = u/(SCALE_SQUARED*(tension+u*load))
    time = grid.vertex_average(det_root+load)
    rulers = np.empty_like(grid.rulers)
    for i in range(3):
        for j in range(i, 3):
            pair = field[i]*field[j]
            correction = pair/SCALE_SQUARED
            numerator = grid.vertex_average(
                det_root*(transverse*float(i==j)+parallel*pair)+correction)
            rulers[:, i, j] = rulers[:, j, i] = np.divide(
                numerator, time, out=np.full_like(time, float(i==j)), where=time>0)
    return rulers


def graph_replay(counts):
    data = []
    for count in counts:
        cells = Cubes.formed(seam.grow(count))
        grid = DeterminantOptics(cells)
        sites = square(grid.mesh)
        paths = grid.mesh.x[sites]
        field = (grid.d1_scaled @ potential(cells))[np.asarray(grid.face)]
        dressed = dressed_stencil(grid, field)
        old_turn, _ = ruler_cone_angle(grid, paths, sites, grid.rulers)
        ruler_turn, frame = ruler_cone_angle(grid, paths, sites, dressed)
        inverse, connection = extract(grid, sites)
        marker_turn = turn(paths, connection, frame)
        slot = int(np.flatnonzero(sites==grid.mesh.center)[0])
        gauss = grid.gauss()
        assert max(gauss) < 1e-10 and grid.mass_defect < 1e-11
        row = {"records": count, "spacing": grid.mesh.h,
               "undressed_ruler_turn_radians": old_turn, "dressed_ruler_turn_radians": ruler_turn,
               "relaxed_carrier_turn_radians": marker_turn,
               "relative_turn_discrepancy": abs(marker_turn/ruler_turn-1),
               "dressed_ruler_bxy": float(dressed[grid.mesh.center, 0, 1]),
               "relaxed_carrier_bxy": float(inverse[slot, 0, 1]),
               "relative_gauss_error": gauss}
        del grid, field, dressed

        grid = DeterminantOptics(cells, TILT)
        grid.rulers = dressed_stencil(
            grid, np.broadcast_to(TILT[:, None], (3, len(grid.vertices))))
        row["diagonal_shear"] = diagonal_readout(grid)
        data.append(row)
        print(f"{count:,} records, turn discrepancy {row['relative_turn_discrepancy']:.5g}",
              file=sys.stderr, flush=True)
    if counts[-1] == 262144:
        fine = data[-1]
        assert fine["relative_turn_discrepancy"] < .025
        assert abs(fine["diagonal_shear"]["ruler_shear"]+.25) < .0002
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", nargs="+", type=int, default=(4096,32768,262144))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    results = {"covariance": covariant_matching(), "homogeneous_ruler": homogeneous_replay(),
               "loaded_open_partner": loaded_stiffness(), "graph": graph_replay(args.counts)}
    args.output.write_text(json.dumps(results, indent=2)+"\n")


if __name__ == "__main__":
    main()
