"""Local compact extension of the metric edge and plaquette wave test."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags
from scipy.sparse.linalg import LinearOperator, cg

from metric_one_form import (
    HERE, IDENTITY, J_SHEAR, WAVENUMBER, Cubes, HodgeWave,
    central_loop, mass_matrix, measured_connection, ruler_loop, rulers, seam,
)


class CompactWave(HodgeWave):
    def __init__(self, cells, a, coframe):
        super().__init__(cells, a, coframe)
        coverage, _ = mass_matrix(
            cells.edge_samples, cells.edge_axis, cells.mesh.i, np.ones(cells.mesh.n),
            cells.corners, IDENTITY,
        )
        inverse_energy, _ = mass_matrix(
            cells.edge_samples, cells.edge_axis, cells.mesh.i, np.sqrt(a),
            cells.corners, self.G / self.volume,
        )
        inv_coverage = diags(1 / coverage.diagonal(), format="csr")
        self.electric = inv_coverage @ inverse_energy @ inv_coverage
        self.electric_invdiag = 1 / self.electric.diagonal()
        self.electric_pre = LinearOperator(self.electric.shape, matvec=lambda x: self.electric_invdiag * x)

    def electric_momentum(self, electric_field):
        momentum = np.empty_like(electric_field)
        values, answers = (
            (electric_field[None], momentum[None]) if electric_field.ndim == 1
            else (electric_field.T, momentum.T)
        )
        for rhs, out in zip(values, answers):
            answer, flag = cg(
                self.electric, rhs, rtol=3e-13, atol=0., maxiter=100, M=self.electric_pre,
            )
            assert flag == 0
            out[:] = answer
        return momentum

    def laplacian(self, forms):
        d0, h = self.cells.d0, self.cells.mesh.h
        divergence = (d0.T @ self.electric_momentum(forms)) / self.m0[:, None]
        return self.electric @ self.curl_stiffness(forms) + (d0 @ divergence) / h**2

    def gauss_test(self):
        c = self.cells
        seed = np.zeros(self.m2.shape[0])
        seed[c.face_id[c.mesh.center, 2]] = 1.
        momentum = c.d1.T @ (self.m2 @ seed)
        field = self.electric @ momentum
        recovered = self.electric_momentum(field)
        return float(np.linalg.norm(c.d0.T @ recovered) / np.linalg.norm(momentum))

    def spectrum(self, k):
        c, mesh = self.cells, self.cells.mesh
        phase = np.exp(1j * (c.midpoints @ k))
        basis = phase[:, None] * IDENTITY[c.edge_axis]
        rows = c.edge_id[mesh.center]
        observation = phase[rows, None]
        symb_electric = (self.electric @ basis)[rows] / observation
        stiffness = self.curl_stiffness(basis)[rows] / observation
        defect = max(np.max(np.abs(m - m.conj().T)) for m in (symb_electric, stiffness))
        assert defect < 1e-10
        mass = np.linalg.inv((symb_electric + symb_electric.conj().T) / 2)
        values, modes = eigh((stiffness + stiffness.conj().T) / 2, mass)
        gradient = 2 * np.sin(mesh.h * k / 2) / mesh.h
        momentum = mass @ modes[:, 1:]
        gauss = np.linalg.norm(gradient @ momentum) / (np.linalg.norm(gradient) * np.linalg.norm(momentum))
        continuum = float(self.a[mesh.center] * k @ np.linalg.solve(self.G, k))
        assert abs(values[0]) < 1e-10 and values[1] > 0
        return {
            "transverse_omega_squared": values[1:].tolist(),
            "continuum_omega_squared": continuum,
            "max_relative_error": float(np.max(np.abs(values[1:] / continuum - 1))),
            "Gauss_defect": float(gauss),
            "null_eigenvalue": float(values[0]),
        }


def compact_evolution(wave, slots):
    c, h = wave.cells, wave.cells.mesh.h
    dt = 2.56 * h / slots
    angle = np.zeros(c.d0.shape[0])
    angle[c.edge_id[c.mesh.center, 2]] = 0.3
    seed = np.zeros(c.d1.shape[0])
    seed[c.face_id[c.mesh.center, 2]] = 0.08
    momentum = c.d1.T @ seed
    mdiag = wave.m2.diagonal()

    def magnetic(state):
        plaquette = c.d1 @ state
        s = np.sin(plaquette)
        cos = np.cos(plaquette)
        v = wave.m2 @ s
        gap = 1 - cos
        energy = (s @ v + (gap**2) @ mdiag) / (2 * h**2)
        force = c.d1.T @ (cos * v + mdiag * gap * s) / h**2
        return energy, force, float(np.max(np.abs(plaquette)))

    magnetic_energy, force, max_angle = magnetic(angle)
    initial_energy = magnetic_energy + momentum @ (wave.electric @ momentum) / 2
    energy_error = gauss_error = 0.0
    for i in range(slots):
        momentum -= dt / 2 * force
        angle += dt * (wave.electric @ momentum)
        magnetic_energy, force, peak = magnetic(angle)
        max_angle = max(max_angle, peak)
        momentum -= dt / 2 * force
        if (i + 1) % (slots // 16) == 0:
            energy = magnetic_energy + momentum @ (wave.electric @ momentum) / 2
            energy_error = max(energy_error, abs(energy / initial_energy - 1))
            gauss_error = max(gauss_error, np.linalg.norm(c.d0.T @ momentum) / np.linalg.norm(momentum))
    return {
        "steps": slots, "step_over_h": dt / h,
        "max_sampled_relative_energy_error": float(energy_error),
        "max_sampled_relative_Gauss_error": float(gauss_error),
        "largest_plaquette_angle": max_angle,
    }


def run():
    previous = json.loads((HERE.parent / "native_marker" / "results.json").read_text())["formed"][-1]["growth"]
    mesh = seam.grow(previous["n"])
    assert mesh.growth == previous
    c = Cubes.formed(mesh)
    chi, _ = seam.smooth_profile(mesh.x)
    a = seam.availability(chi)
    scalar = mesh.h**2 * mesh.laplacian((a[mesh.i] + a[mesh.j]) / 2)
    calibrated, _ = rulers(mesh, a, scalar)
    loop = central_loop(mesh)

    live = CompactWave(c, calibrated, J_SHEAR)
    connection = measured_connection(live, loop, True)
    ruler, smooth = ruler_loop(mesh, calibrated, J_SHEAR, loop)
    stages = [compact_evolution(live, slots) for slots in (64, 128)]
    uniform = CompactWave(c, np.full(mesh.n, calibrated[mesh.center]), J_SHEAR)
    p = WAVENUMBER / math.sqrt(2)
    plus = uniform.spectrum(np.array([p, p, 0.]))
    minus = uniform.spectrum(np.array([p, -p, 0.]))
    a0 = stages[0]["max_sampled_relative_energy_error"]
    a1 = stages[1]["max_sampled_relative_energy_error"]
    gates = {
        "combined_orientation_within_five_percent": abs(connection["recovered_loop_angle"] / smooth - 1) < .05,
        "combined_mixed_metric_within_five_percent": abs(
            connection["same_operator_center_Bxy"] / connection["center_Bxy_ruler"] - 1
        ) < .05,
        "split_and_two_percent_dispersion": (
            max(plus["transverse_omega_squared"]) < min(minus["transverse_omega_squared"])
            and max(plus["max_relative_error"], minus["max_relative_error"]) < .02
        ),
        "constraint_preserved": max(
            plus["Gauss_defect"], minus["Gauss_defect"],
            *(stage["max_sampled_relative_Gauss_error"] for stage in stages)
        ) < 1e-10,
        "quadratic_step_refinement": a0 > 3 * a1,
    }
    return {
        "growth": mesh.growth,
        "local_electric_matrix_entries": int(live.electric.nnz),
        "combined_optical_shear": {
            **connection,
            "discrete_ruler_angle": ruler,
            "smooth_ruler_angle": smooth,
            "coexact_Gauss_readout": live.gauss_test(),
        },
        "diagonal_plus": plus, "diagonal_minus": minus,
        "classical_compact_evolution": stages,
        "gates": {name: bool(passed) for name, passed in gates.items()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2) + "\n")


if __name__ == "__main__":
    main()
