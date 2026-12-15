"""Metric-weighted one-form waves on the archived formed cubical supports."""

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh, expm
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import LinearOperator, cg

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "native_marker"))
from native_marker import phase_matrix, rulers, xy_angle
import seam


IDENTITY = np.eye(3)
J_SHEAR = IDENTITY.copy()
J_SHEAR[0, 1] = 0.2
WAVENUMBER = 3.0
DIFFERENCE_STEPS = (2.0**-13, 2.0**-14)


def incidence(indices, signs, width):
    rows = np.repeat(np.arange(len(indices), dtype=np.int32), len(signs))
    values = np.tile(np.asarray(signs, dtype=np.int8), len(indices))
    return coo_matrix((values, (rows, indices.ravel())), shape=(len(indices), width)).tocsr()


@dataclass
class Cubes:
    mesh: seam.Mesh
    edge_id: np.ndarray
    face_id: np.ndarray
    edge_axis: np.ndarray
    face_axis: np.ndarray
    face_origin: np.ndarray
    midpoints: np.ndarray
    corners: np.ndarray
    edge_samples: np.ndarray
    face_samples: np.ndarray
    d0: object
    d1: object
    incidence_error: tuple

    @classmethod
    def formed(cls, mesh):
        origin, axis = np.where(mesh.outgoing >= 0)
        end = mesh.outgoing[origin, axis]
        assert np.array_equal(origin, mesh.i) and np.array_equal(end, mesh.j)
        edge_id = np.full(mesh.outgoing.shape, -1, dtype=np.int32)
        edge_id[origin, axis] = np.arange(len(origin), dtype=np.int32)
        d0 = incidence(np.column_stack([origin, end]), (-1, 1), mesh.n)
        face_id = np.full(mesh.outgoing.shape, -1, dtype=np.int32)
        starts = []
        boundaries = []
        normals = []
        offset = 0
        for r in range(3):
            s, t = (r + 1) % 3, (r + 2) % 3
            v = np.flatnonzero((mesh.outgoing[:, s] >= 0) & (mesh.outgoing[:, t] >= 0))
            vs, vt = mesh.outgoing[v, s], mesh.outgoing[v, t]
            opposite = mesh.outgoing[vs, t]
            assert np.array_equal(opposite, mesh.outgoing[vt, s])
            active = opposite >= 0
            v, vs, vt = v[active], vs[active], vt[active]
            face_id[v, r] = np.arange(offset, offset + len(v), dtype=np.int32)
            offset += len(v)
            starts.append(v)
            normals.append(np.full(len(v), r, dtype=np.int8))
            boundaries.append(np.column_stack([
                edge_id[v, s], edge_id[vs, t], edge_id[vt, s], edge_id[v, t],
            ]))
        d1 = incidence(np.concatenate(boundaries), (1, 1, -1, -1), len(origin))

        lower = np.flatnonzero(np.all((face_id >= 0) & (mesh.outgoing >= 0), axis=1))
        active = np.all(face_id[mesh.outgoing[lower], np.arange(3)] >= 0, axis=1)
        lower = lower[active]
        corners = np.empty((8, len(lower)), dtype=np.int32)
        corners[0] = lower
        for b in range(1, 8):
            lowest = b & -b
            corners[b] = mesh.outgoing[corners[b ^ lowest], lowest.bit_length() - 1]
        assert np.min(corners) >= 0
        cube_edges = np.empty(corners.shape + (3,), dtype=np.int32)
        cube_faces = np.empty_like(cube_edges)
        for b in range(8):
            for r in range(3):
                bit = 1 << r
                cube_edges[b, :, r] = edge_id[corners[b & ~bit], r]
                cube_faces[b, :, r] = face_id[corners[b & bit], r]
        assert np.min(cube_edges) >= 0 and np.min(cube_faces) >= 0
        outer = face_id[mesh.outgoing[lower], np.arange(3)]
        d2 = incidence(np.column_stack([face_id[lower], outer]), (-1, -1, -1, 1, 1, 1), offset)
        c10, c21 = d1 @ d0, d2 @ d1
        assert c10.count_nonzero() == c21.count_nonzero() == 0
        return cls(
            mesh, edge_id, face_id, axis, np.concatenate(normals), np.concatenate(starts),
            (mesh.x[origin] + mesh.x[end]) / 2, corners, cube_edges, cube_faces,
            d0, d1, (int(c10.count_nonzero()), int(c21.count_nonzero())),
        )


def mass_matrix(samples, labels, origins, vertex_factor, corners, tensor):
    n = len(labels)
    weight = vertex_factor[corners].ravel() / 8
    diag = np.zeros(n)
    for r in range(3):
        diag += tensor[r, r] * np.bincount(samples[..., r].ravel(), weights=weight, minlength=n)
    unsupported = diag == 0
    diag[unsupported] = vertex_factor[origins[unsupported]] * tensor[labels[unsupported], labels[unsupported]] / 8
    result = diags(diag, format="csr")
    for r in range(3):
        for s in range(r + 1, 3):
            if tensor[r, s] != 0:
                block = coo_matrix(
                    (tensor[r, s] * weight, (samples[..., r].ravel(), samples[..., s].ravel())),
                    shape=(n, n),
                ).tocsr()
                result = result + block + block.T
    return result, int(np.count_nonzero(unsupported))


class HodgeWave:
    def __init__(self, cells, availability, coframe):
        self.cells = cells
        self.a = availability
        self.J = coframe
        self.G = coframe.T @ coframe
        self.volume = np.linalg.det(coframe)
        assert self.volume > 0 and np.min(availability) > 0
        vfac = self.volume * availability**-1.5
        self.m0 = np.bincount(cells.corners.ravel(), weights=vfac[cells.corners].ravel() / 8, minlength=cells.mesh.n)
        isolated = self.m0 == 0
        self.m0[isolated] = vfac[isolated] / 8
        self.m1, u1 = mass_matrix(
            cells.edge_samples, cells.edge_axis, cells.mesh.i, availability**-0.5,
            cells.corners, self.volume * np.linalg.inv(self.G),
        )
        self.m2, u2 = mass_matrix(
            cells.face_samples, cells.face_axis, cells.face_origin, availability**0.5,
            cells.corners, self.G / self.volume,
        )
        self.unsupported_rows = (int(np.count_nonzero(isolated)), u1, u2)
        self.inv1 = 1 / self.m1.diagonal()
        self.diagonal = self.m1.nnz == self.m1.shape[0]
        self.preconditioner = LinearOperator(self.m1.shape, matvec=lambda x: self.inv1 * x)
        self.max_solve_relative_residual = 0.0

    def solve1(self, value):
        if self.diagonal:
            factor = self.inv1 if value.ndim == 1 else self.inv1[:, None]
            return factor * value
        result = np.empty_like(value)
        values, outputs = (value[None], result[None]) if value.ndim == 1 else (value.T, result.T)
        for rhs, out in zip(values, outputs):
            solution, flag = cg(self.m1, rhs, rtol=3e-13, atol=0., maxiter=100, M=self.preconditioner)
            assert flag == 0
            residual = np.linalg.norm(self.m1 @ solution - rhs) / max(np.linalg.norm(rhs), 1e-30)
            self.max_solve_relative_residual = max(self.max_solve_relative_residual, float(residual))
            out[:] = solution
        return result

    def curl_stiffness(self, forms):
        d1 = self.cells.d1
        return (d1.T @ (self.m2 @ (d1 @ forms))) / self.cells.mesh.h**2

    def laplacian(self, forms):
        d0 = self.cells.d0
        divergence = (d0.T @ (self.m1 @ forms)) / self.m0[:, None]
        return self.solve1(self.curl_stiffness(forms)) + (d0 @ divergence) / self.cells.mesh.h**2

    def gauss_test(self):
        c = self.cells
        seed = np.zeros(self.m2.shape[0])
        stamp = c.face_id[c.mesh.center, 2]
        assert stamp >= 0
        seed[stamp] = 1
        field = self.solve1(c.d1.T @ (self.m2 @ seed))
        gauss = c.d0.T @ (self.m1 @ field)
        advanced = self.curl_stiffness(field)
        return {
            "relative_divergence_of_coexact_marker": float(np.linalg.norm(gauss) / np.linalg.norm(self.m1 @ field)),
            "relative_divergence_of_curl_acceleration": float(np.linalg.norm(c.d0.T @ advanced) / np.linalg.norm(advanced)),
        }


def central_loop(mesh):
    center = mesh.center
    west = mesh.incoming[center, 0]
    north = mesh.outgoing[center, 1]
    northwest = mesh.outgoing[west, 1]
    assert mesh.incoming[north, 0] == northwest and min(center, west, north, northwest) >= 0
    return np.array([west, center, north, northwest])


def measured_connection(wave, vertices, include_mixed):
    """Read the first-derivative skew by affine-envelope commutators."""
    cells, mesh, a, J = wave.cells, wave.cells.mesh, wave.a, wave.J
    edge_a = (a[mesh.i]**-0.5 + a[mesh.j]**-0.5) / 2
    background = edge_a[:, None] * J[:, cells.edge_axis].T
    source = wave.laplacian(background)
    left = cells.edge_id[vertices]
    right = cells.edge_id[mesh.incoming[vertices], np.arange(3)]
    assert np.min(left) >= 0 and np.min(right) >= 0
    inverse_frame = np.sqrt(a[vertices])[:, None, None] * np.linalg.inv(J).T

    def local(form):
        averaged = (form[left] + form[right]) / 2
        return inverse_frame @ averaged

    coordinates = cells.midpoints[:, :2]
    linear = []
    skew = []
    for k in range(2):
        x = coordinates[:, k, None]
        action = wave.laplacian(x * background)
        linear.append(action)
        response = local(action - x * source)
        skew.append((response - np.swapaxes(response, -1, -2)) / 2)
    q = wave.G[None, :2, :2] / a[vertices, None, None]
    connection = 0.5 * np.einsum("vij,jvab->viab", q, np.array(skew))
    result = {}
    clock = IDENTITY
    position = mesh.x[vertices]
    for i in range(len(vertices)):
        j = (i + 1) % len(vertices)
        dx = position[j, :2] - position[i, :2]
        clock = expm(np.einsum("i,iab->ab", dx, (connection[i] + connection[j]) / 2)) @ clock
    result["recovered_loop_angle"] = float(xy_angle(clock))

    if include_mixed:
        x, y = coordinates[:, 0, None], coordinates[:, 1, None]
        mixed = local(wave.laplacian(x * y * background) - y * linear[0] - x * linear[1] + x * y * source)
        i = int(np.flatnonzero(vertices == mesh.center)[0])
        result["same_operator_center_Bxy"] = float(-np.trace(mixed[i]) / 6)
        result["center_Bxy_ruler"] = float(a[mesh.center] * np.linalg.inv(wave.G)[0, 1])
    return result


def ruler_loop(mesh, availability, J, loop):
    from_wave_rates = IDENTITY
    analytic = IDENTITY
    derivative = mesh.gradient(-0.5 * np.log(availability))
    J_inverse = np.linalg.inv(J)
    nodes, weights = np.polynomial.legendre.leggauss(16)
    for first, second in zip(loop, np.roll(loop, -1)):
        dx = mesh.x[second] - mesh.x[first]
        physical_step = J @ dx
        grad = (derivative[first] + derivative[second]) / 2
        from_wave_rates = phase_matrix(physical_step, J_inverse.T @ grad) @ from_wave_rates
        quadrature = mesh.x[first] + dx * (nodes[:, None] + 1) / 2
        chi, grad_chi = seam.smooth_profile(quadrature)
        grad_sigma = -seam.availability_prime(chi)[:, None] * grad_chi / (2 * seam.availability(chi)[:, None])
        analytic = phase_matrix(physical_step, J_inverse.T @ (weights @ grad_sigma / 2)) @ analytic
    return float(xy_angle(from_wave_rates)), float(xy_angle(analytic))


def optical_case(cells, a, coframe, loop, mixed):
    wave = HodgeWave(cells, a, coframe)
    data = measured_connection(wave, loop, mixed)
    ruler, exact = ruler_loop(cells.mesh, a, coframe, loop)
    return {
        **data,
        "independently_reconstructed_ruler_angle": ruler,
        "smooth_ruler_angle": exact,
        "angle_ratio_to_smooth_ruler": float(data["recovered_loop_angle"] / exact),
        "orphan_vertices_edges_faces": wave.unsupported_rows,
        "largest_mass_solve_relative_residual": wave.max_solve_relative_residual,
        **wave.gauss_test(),
    }


def spectral_sample(wave, wavevector):
    c, mesh = wave.cells, wave.cells.mesh
    phase = np.exp(1j * (c.midpoints @ wavevector))
    samples = phase[:, None] * IDENTITY[c.edge_axis]
    edges = c.edge_id[mesh.center]
    observation = phase[edges, None]
    mass = (wave.m1 @ samples)[edges] / observation
    stiffness = wave.curl_stiffness(samples)[edges] / observation
    defect = max(np.max(np.abs(mass - mass.conj().T)), np.max(np.abs(stiffness - stiffness.conj().T)))
    assert defect < 1e-10
    eigenvalues, modes = eigh((stiffness + stiffness.conj().T) / 2, (mass + mass.conj().T) / 2)
    gradient = 2 * np.sin(mesh.h * wavevector / 2) / mesh.h
    displacement = mass @ modes[:, 1:]
    gauss = np.linalg.norm(gradient @ displacement) / (np.linalg.norm(gradient) * np.linalg.norm(displacement))
    assert abs(eigenvalues[0]) < 1e-10 and eigenvalues[1] > 0 and gauss < 1e-10
    expected = wave.a[mesh.center] * wavevector @ np.linalg.solve(wave.G, wavevector)
    return {
        "continuum_omega_squared": float(expected),
        "transverse_eigenvalues": eigenvalues[1:].tolist(),
        "longitudinal_eigenvalue": float(eigenvalues[0]),
        "relative_Gauss_defect": float(gauss),
        "Hermiticity_defect": float(defect),
        "max_relative_spectral_error": float(np.max(np.abs(eigenvalues[1:] / expected - 1))),
    }


def frozen_shear(cells, a0):
    homogeneous = np.full(cells.mesh.n, a0)
    wave = HodgeWave(cells, homogeneous, J_SHEAR)
    p = WAVENUMBER / math.sqrt(2)
    plus, minus = np.array([p, p, 0.]), np.array([p, -p, 0.])
    scored = {
        "axes": [spectral_sample(wave, WAVENUMBER * direction) for direction in IDENTITY],
        "diagonal_plus": spectral_sample(wave, plus),
        "diagonal_minus": spectral_sample(wave, minus),
    }
    unsheared = HodgeWave(cells, homogeneous, IDENTITY)
    baseline = [spectral_sample(unsheared, k) for k in (plus, minus)]
    scored["unsheared_diagonals"] = baseline
    scored["flat_central_turn"] = measured_connection(unsheared, central_loop(cells.mesh), False)["recovered_loop_angle"]
    scored["two_polarization_split_Bxy"] = (
        np.mean(scored["diagonal_plus"]["transverse_eigenvalues"])
        - np.mean(scored["diagonal_minus"]["transverse_eigenvalues"])
    ) / (4 * p**2)
    return scored


def scalar_shift(cells, chi):
    mesh = cells.mesh
    X, Y, _ = mesh.x.T
    cut = seam.plateau(mesh.x)
    lapse = seam.radial_bump(mesh.x, .23)
    shift = np.column_stack([Y * cut, np.zeros((mesh.n, 2))])
    strain = mesh.gradient(shift)
    u = cut * (X + Y)
    du = np.einsum("va,va->v", shift, mesh.gradient(u))
    dchi = np.einsum("va,va->v", shift, mesh.gradient(chi))
    active = lapse[cells.corners] > 0
    vertices, axes = cells.corners[active], cells.edge_samples[active]
    jacobian = strain[vertices]

    def correction(t):
        J = IDENTITY + t * jacobian
        metric = np.linalg.inv(np.swapaxes(J, 1, 2) @ J) - IDENTITY
        field = u + t * du
        differences = (field[mesh.j] - field[mesh.i]) / mesh.h
        grad = differences[axes]
        value = np.einsum("va,vab,vb->v", grad, metric, grad)
        return float(mesh.h3 / 16 * np.sum(lapse[vertices] * seam.availability(chi[vertices] + t * dchi[vertices]) * value))

    previous = seam.shear_test(mesh, chi, True)
    baseline = previous["residual_over_integral_Na"]
    changes = [(correction(s) - correction(-s)) / (2 * s * previous["integral_Na"]) for s in DIFFERENCE_STEPS]
    return {
        "axial_residual": baseline,
        "metric_correction": changes[-1],
        "corrected_residual": baseline + changes[-1],
        "step_halving_delta": abs(changes[0] - changes[1]),
    }


def magnetic_shift(cells, a, grad_a):
    mesh = cells.mesh
    x, y, _ = mesh.x.T
    lapse = seam.radial_bump(mesh.x, .23)
    radial_squared = np.sum(mesh.x**2, axis=1) / .23**2
    derivative = np.zeros(mesh.n)
    include = radial_squared < 1
    derivative[include] = -2 * x[include] / .23**2 * lapse[include] / (1 - radial_squared[include])**2
    advected_lapse = y * derivative
    advected_a = y * grad_a[:, 0]
    active = lapse[cells.corners] > 0
    vertices, faces = cells.corners[active], cells.face_samples[active]
    f = np.where(cells.edge_axis == 2, cells.midpoints[:, 0] + cells.midpoints[:, 1], 0.)
    df = np.where(cells.edge_axis == 2, cells.midpoints[:, 1], 0.)
    flux = cells.d1 @ f / mesh.h
    dflux = cells.d1 @ df / mesh.h
    b, db = flux[faces], dflux[faces]

    def evaluate(t, smearing, carry_coframe):
        J = IDENTITY.copy()
        if carry_coframe:
            J[0, 1] = t
        moved = (b + t * db) @ J.T
        energy = np.sum(moved**2, axis=1) / np.linalg.det(J)
        return float(mesh.h3 / 16 * np.sum(smearing[vertices] * np.sqrt(a[vertices] + t * advected_a[vertices]) * energy))

    normalization = mesh.h3 * np.sum(lapse * np.sqrt(a))
    z = evaluate(0., advected_lapse, False)
    residuals = {}
    for carry, label in ((False, "fixed_coframe"), (True, "carried_coframe")):
        values = [
            ((evaluate(t, lapse, carry) - evaluate(-t, lapse, carry)) / (2 * t) + z) / normalization
            for t in DIFFERENCE_STEPS
        ]
        residuals[label] = values[-1]
        residuals[label + "_step_halving_delta"] = abs(values[0] - values[1])
    return residuals


def case(expect):
    mesh = seam.grow(expect["n"])
    assert mesh.growth == expect
    cells = Cubes.formed(mesh)
    chi, grad_chi = seam.smooth_profile(mesh.x)
    a = seam.availability(chi)
    scalar = mesh.h**2 * mesh.laplacian((a[mesh.i] + a[mesh.j]) / 2)
    calibrated, info = rulers(mesh, a, scalar)
    loop = central_loop(mesh)
    results = {
        "growth": mesh.growth,
        "cochain_cells_0_to_3": [mesh.n, len(mesh.i), len(cells.face_axis), cells.corners.shape[1]],
        "incidence_identity_nonzeros": cells.incidence_error,
        "ruler_calibration": info,
        "optical": optical_case(cells, calibrated, IDENTITY, loop, False),
        "optical_with_shear": optical_case(cells, calibrated, J_SHEAR, loop, True),
        "frozen_shear": frozen_shear(cells, calibrated[mesh.center]),
        "recorded_scalar_normal_shift": scalar_shift(cells, chi),
        "one_form_magnetic_normal_shift": magnetic_shift(cells, calibrated, seam.availability_prime(chi)[:, None] * grad_chi),
    }
    print(f"Checked the metric one-form operator on {mesh.n:,} formed records", file=sys.stderr, flush=True)
    return results


def acceptance(fine):
    tests = {}
    for label in ("optical", "optical_with_shear"):
        r = fine[label]
        tests[label + "_angle_within_five_percent"] = abs(r["angle_ratio_to_smooth_ruler"] - 1) < .05
        tests[label + "_Gauss"] = max(
            r["relative_divergence_of_coexact_marker"], r["relative_divergence_of_curl_acceleration"]
        ) < 1e-10
    s = fine["frozen_shear"]
    tests["two_transverse_branches_resolve_shear"] = (
        max(s["diagonal_plus"]["transverse_eigenvalues"]) < min(s["diagonal_minus"]["transverse_eigenvalues"])
    )
    tests["two_percent_shear_dispersion"] = max(
        s[key]["max_relative_spectral_error"] for key in ("diagonal_plus", "diagonal_minus")
    ) < .02
    tests["mixed_coefficient_same_nonuniform_operator"] = abs(
        fine["optical_with_shear"]["same_operator_center_Bxy"] / fine["optical_with_shear"]["center_Bxy_ruler"] - 1
    ) < .05
    tests["flat_orientation"] = abs(s["flat_central_turn"]) < 1e-10
    tests["scalar_normal_shift"] = abs(fine["recorded_scalar_normal_shift"]["corrected_residual"]) < .02
    tests["magnetic_normal_shift"] = abs(fine["one_form_magnetic_normal_shift"]["carried_coframe"]) < .02
    return {name: bool(passed) for name, passed in tests.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    pinned = json.loads((HERE.parent / "native_marker" / "results.json").read_text())["formed"]
    results = [case(run["growth"]) for run in pinned]
    args.output.write_text(json.dumps({"runs": results, "finest_gates": acceptance(results[-1])}, indent=2) + "\n")


if __name__ == "__main__":
    main()
