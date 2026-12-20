"""Read the reciprocal-record Hamiltonian on the actual grown cubical graph."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
FRAMEWORK = HERE.parent
sys.path.insert(0, str(FRAMEWORK / "grut_first_realization_20261213" / "metric_one_form"))
from metric_one_form import Cubes, seam


ANGLES = (0.1, 0.35, 1.)
IDENTITY = np.eye(3)


def coverage(indices, length):
    values = np.bincount(indices.ravel(), minlength=length) / 8
    values[values == 0] = 1/8
    return values


def corner_transfer(samples, corners, frame_direction, shape):
    # Only the slots selected by the nonzero components of the uniform flux.
    which = np.flatnonzero(frame_direction)
    endpoints = samples[..., which].ravel()
    locations = np.broadcast_to(corners[..., None], samples[..., which].shape).ravel()
    weights = np.broadcast_to(frame_direction[which]/8, samples[..., which].shape).ravel()
    return coo_matrix((weights, (endpoints, locations)), shape=shape).tocsr()


class GrownRecord:
    def __init__(self, cells):
        self.cells = cells
        self.h = cells.mesh.h
        self.d0, self.d1 = cells.d0, cells.d1
        self.wv = coverage(cells.corners, cells.mesh.n)
        self.we = coverage(cells.edge_samples, self.d0.shape[0])
        self.wf = coverage(cells.face_samples, self.d1.shape[0])
        direction = np.array([0., 0., 1.])
        self.edge_to_record = corner_transfer(cells.edge_samples, cells.corners, direction, self.d0.shape)
        self.face_to_record = corner_transfer(cells.face_samples, cells.corners, direction, (self.d1.shape[0], cells.mesh.n))
        self.u = 1/np.sqrt(2)

    def vertex_laplacian(self, form):
        return self.d0.T @ (self.we*(self.d0 @ form)) / (self.wv*self.h**2)

    def linear(self, a, d, r, chi, pr, pc):
        b = self.d1 @ a / self.h
        electric = (d-(self.edge_to_record @ chi)/self.we) / self.u
        dual = self.u*(self.wf*b + self.face_to_record @ r)
        magnetic_pull = self.face_to_record.T @ b / self.wv
        electric_pull = self.edge_to_record.T @ d / self.wv
        return (
            -electric,
            (self.d1.T @ dual)/(self.we*self.h),
            pr, self.u**2*pc,
            -self.vertex_laplacian(r)-r/self.u-self.u*magnetic_pull,
            (-self.vertex_laplacian(chi)-2*self.u*chi + self.u*electric_pull)/self.u**2,
        )

    def bulk_matrix(self, k):
        mesh = self.cells.mesh
        row = mesh.center
        ev = np.exp(1j*k*mesh.x[:,0])
        ee = np.exp(1j*k*self.cells.midpoints[:,0])
        ey, ez = self.cells.edge_id[row, 1:]
        o = np.empty((8, 8), dtype=complex)
        gauge = 0.
        leak = 0.
        for col in range(8):
            a = np.zeros(self.d0.shape[0], dtype=complex)
            d = np.zeros_like(a)
            r, chi, pr, pc = np.zeros((4, mesh.n), dtype=complex)
            if col < 4:
                direction = 1 + col % 2
                target = a if col < 2 else d
                present = self.cells.edge_axis == direction
                target[present] = ee[present]
            else:
                (r, chi, pr, pc)[col-4][:] = ev
            da, dd, dr, dc, dpr, dpc = self.linear(a, d, r, chi, pr, pc)
            canonical = self.we*dd
            gauge = max(gauge, float(np.linalg.norm(self.d0.T @ canonical)/max(np.linalg.norm(canonical), 1e-30)))
            ex = self.cells.edge_id[row, 0]
            leak = max(leak, abs(da[ex]), abs(dd[ex]))
            o[:, col] = [
                da[ey]/ee[ey], da[ez]/ee[ez], dd[ey]/ee[ey], dd[ez]/ee[ez],
                dr[row]/ev[row], dc[row]/ev[row], dpr[row]/ev[row], dpc[row]/ev[row],
            ]
        assert gauge < 1e-12 and leak < 1e-11
        return o, gauge, float(leak)


def branches(grid, k):
    o, gauge, leak = grid.bulk_matrix(k)
    omega = []
    for indices in ((0, 2, 4, 6), (1, 3, 5, 7)):
        block = o[np.ix_(indices, indices)]
        ev = np.linalg.eigvals(block)
        assert np.max(np.abs(ev.real)) < 1e-9
        omega.append(np.sort(ev.imag[ev.imag>0]))
    observed = np.array(omega)**2
    periodic_k = 2*np.sin(k*grid.h/2)/grid.h
    mu_squared = 1/grid.u
    reference = []
    for factor in (np.cos(k*grid.h/2)**2, 1.):
        split = np.sqrt(mu_squared**2+4*grid.u*periodic_k**2*factor)
        reference.append(periodic_k**2 + .5*np.array([mu_squared-split, mu_squared+split]))
    error = float(np.max(np.abs(observed-reference)))
    assert error < 1e-9
    return {
        "k": k,
        "squared_poles_both_polarizations": observed.tolist(),
        "lower_squared_frequency_split": float(abs(observed[0,0]-observed[1,0])),
        "max_staggered_formula_error": error, "relative_gauge_defect": gauge,
        "longitudinal_response_at_center": leak,
    }


def scalar_shear(grid):
    cells = grid.cells
    mesh = cells.mesh
    # Quadratic ruler stress from the variational energy with tilted fixed flux.
    b = np.array([1., -1., 0.])/np.sqrt(6)
    u = 1/np.sqrt(1+b@b)
    potential = .5*(u+1/u-2)
    density_mag = .5*u*(b@b)
    pressure = (density_mag-potential)*IDENTITY-u*np.outer(b, b)
    optical = (IDENTITY-pressure)/(1+density_mag+potential)
    assert abs(optical[0,1]+.125)<1e-13
    corner_fields = cells.edge_samples
    k1 = 1/np.sqrt(2)
    chosen = []
    for sign in (1, -1):
        test = np.cos(k1*(mesh.x[:,0]+sign*mesh.x[:,1]))
        grad = (grid.d0 @ test) / mesh.h
        mixed = grad[corner_fields] @ optical
        flux = np.bincount(corner_fields.ravel(), minlength=len(grad), weights=mixed.ravel())/8
        response = grid.d0.T @ flux / (grid.h*grid.wv)
        continuum = np.array([k1,sign*k1,0.]) @ optical @ np.array([k1,sign*k1,0.])
        chosen.append({
            "direction_sign": sign, "measured_omega_squared": float(response[mesh.center]),
            "continuum_omega_squared": float(continuum),
        })
    difference = chosen[0]["measured_omega_squared"]-chosen[1]["measured_omega_squared"]
    return {"inverse_metric_from_ruler_energy": optical.tolist(), "directional_modes": chosen, "measured_shear_split": difference}


def run():
    previous = FRAMEWORK / "grut_first_realization_20261213" / "metric_one_form" / "results.json"
    pinned = json.loads(previous.read_text())["runs"]
    out = []
    for row in pinned:
        mesh = seam.grow(row["growth"]["n"])
        assert mesh.growth == row["growth"]
        cells = Cubes.formed(mesh)
        grid = GrownRecord(cells)
        result = {"growth": mesh.growth, "wave_replays": [branches(grid, k) for k in ANGLES], "neutral_ruler": scalar_shear(grid)}
        print(f"Replayed gauge and record response on {mesh.n:,} formed records", file=sys.stderr, flush=True)
        out.append(result)
    fine, coarse = out[-1], out[0]
    assert fine["wave_replays"][-1]["lower_squared_frequency_split"] < coarse["wave_replays"][-1]["lower_squared_frequency_split"]/10
    assert abs(fine["neutral_ruler"]["measured_shear_split"]+.25)<.005
    return {"formed_graph_runs": out}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2) + "\n")


if __name__ == "__main__":
    main()
