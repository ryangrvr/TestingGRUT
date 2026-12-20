"""Compare held-out diagonal carrier propagation to an independent neutral ruler."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

from grown_record import Cubes, GrownRecord, corner_transfer, scalar_shear, seam


class TiltedFlux(GrownRecord):
    def __init__(self, cells):
        super().__init__(cells)
        self.flux = np.array([1., -1., 0.])/np.sqrt(6)
        self.strength_squared = self.flux @ self.flux
        self.u = 1/np.sqrt(1+self.strength_squared)
        self.edge_to_record = corner_transfer(cells.edge_samples, cells.corners, self.flux, self.d0.shape)
        shape = (self.d1.shape[0], cells.mesh.n)
        self.face_to_record = corner_transfer(cells.face_samples, cells.corners, self.flux, shape)

    def linear(self, a, d, r, chi, pr, pc):
        magnetic_wave = self.d1 @ a / self.h
        electric = (d-(self.edge_to_record @ chi)/self.we) / self.u
        magnetic_load = self.u*(self.wf*magnetic_wave + self.face_to_record @ r)
        magnetic_pull = self.face_to_record.T @ magnetic_wave / self.wv
        electric_pull = self.edge_to_record.T @ d / self.wv
        return (
            -electric,
            (self.d1.T @ magnetic_load)/(self.we*self.h),
            pr, self.u**2*pc,
            -self.vertex_laplacian(r)-r/self.u-self.u*magnetic_pull,
            (-self.vertex_laplacian(chi)-chi/self.u+self.u*electric_pull)/self.u**2,
        )

    def central_poles(self, k, sign):
        mesh = self.cells.mesh
        direction = np.array([1., sign, 0.])/np.sqrt(2)
        wave = direction*k
        discrete_wave = (2/self.h)*np.sin(wave*self.h/2)
        tangent = discrete_wave/np.linalg.norm(discrete_wave)
        vertical = np.array([0., 0., 1.])
        frame = np.column_stack([vertical,np.cross(vertical,tangent)])
        edge_phase = np.exp(1j*(self.cells.midpoints @ wave))
        node_phase = np.exp(1j*(mesh.x @ wave))
        ports = self.cells.edge_id[mesh.center]
        block = np.empty((8,8), dtype=complex)
        gauss = 0.
        for col in range(8):
            a, d = np.zeros((2,self.d0.shape[0]),dtype=complex)
            r, chi, pr, pc = np.zeros((4,mesh.n),dtype=complex)
            if col < 4:
                field = a if col < 2 else d
                field[:] = edge_phase * frame[self.cells.edge_axis,col % 2]
            else:
                (r,chi,pr,pc)[col-4][:] = node_phase
            da, dd, dr, dc, dpr, dpc = self.linear(a,d,r,chi,pr,pc)
            electric = self.we*dd
            gauss = max(gauss,float(np.linalg.norm(self.d0.T @ electric)/max(np.linalg.norm(electric),1e-30)))
            block[:2,col] = frame.T @ (da[ports]/edge_phase[ports])
            block[2:4,col] = frame.T @ (dd[ports]/edge_phase[ports])
            block[4:,col] = np.asarray([dr[mesh.center],dc[mesh.center],dpr[mesh.center],dpc[mesh.center]])/node_phase[mesh.center]
        roots = np.linalg.eigvals(block)
        assert max(abs(roots.real)) < 5e-10 and gauss < 1e-11
        squared = np.sort(roots.imag[roots.imag>0])**2
        assert len(squared) == 4
        return squared, gauss


def run():
    output = []
    for count in (4096,32768,262144):
        grid = TiltedFlux(Cubes.formed(seam.grow(count)))
        ruler = scalar_shear(grid)
        samples = []
        for k in (.1,.05,.025,1.):
            measurement = []
            for i, sign in enumerate((1,-1)):
                squared, gauss = grid.central_poles(k,sign)
                direction = np.array([1.,sign,0.])/np.sqrt(2)
                perpendicular_squared = k*k*(1-(direction @ grid.flux)**2/grid.strength_squared)
                mass_squared = 1/grid.u
                mixing_squared = grid.u*grid.strength_squared
                shift = np.sqrt(mass_squared**2 + 4*mixing_squared*perpendicular_squared)
                photon = k*k+(mass_squared-shift)/2
                selected = ruler["directional_modes"][i]["continuum_omega_squared"]
                measurement.append({"sign": sign, "poles_squared": squared.tolist(), "relative_gauss": gauss,
                                    "continuum_light_pole_squared": float(photon), "independent_neutral_ruler_speed_squared": selected})
            measured = (np.array(measurement[0]["poles_squared"][:2])-measurement[1]["poles_squared"][:2])/k**2
            samples.append({"k":k, "directions":measurement,
                            "light_polarization_shear_coefficients":measured.tolist()})
        fine = np.array(samples[2]["light_polarization_shear_coefficients"])
        assert max(abs(fine+.25))<5e-4
        output.append({"n":count,"link_spacing":grid.h,"independent_neutral_ruler":ruler,"samples":samples})
        print(f"Compared held-out directions on {count:,} formed records", file=sys.stderr, flush=True)
    assert max(abs(np.asarray(output[-1]["samples"][3]["light_polarization_shear_coefficients"])
                   -np.asarray(output[0]["samples"][3]["light_polarization_shear_coefficients"]))) > 1e-6
    return {"formed_graph_runs":output}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(),indent=2)+"\n")


if __name__ == "__main__":
    main()
