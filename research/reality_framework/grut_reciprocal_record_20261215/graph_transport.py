"""Recover marker transport and shear from the flux-prepared reciprocal Hamiltonian."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, cg
from scipy.special import erf

from grown_record import Cubes, seam
from nonlinear_graph import NonlinearGraph


SLOPE = np.array([1.,1.,0.])/np.sqrt(2)
UP = np.array([0.,0.,1.])
WIDTH = .18
DIP = .45
B_FAR = (1/np.sqrt(3))/(1-DIP)


def potential(cells):
    s = cells.midpoints @ SLOPE
    z = B_FAR*(s-DIP*WIDTH*np.sqrt(np.pi/2)*erf(s/(np.sqrt(2)*WIDTH)))
    return z*(cells.edge_axis==2)*seam.plateau(cells.midpoints,.35,.53)


class StaticResponse(NonlinearGraph):
    """Exact finite-graph Schur complement at zero record inertia and zero D."""

    def __init__(self, cells):
        super().__init__(cells)
        magnetic = self.d1_scaled @ potential(cells)
        values = np.stack([magnetic[faces] for faces in self.face],axis=1)
        strength = self.vertex_average(np.sum(values**2,axis=1))
        self.u0 = 1/np.sqrt(1+strength)
        u = self.u0[self.vertices]
        e_weights = np.bincount(self.ce, weights=np.tile(1/u,3),minlength=self.ne)/8
        b_weights = np.bincount(self.cb, weights=np.tile(u,3),minlength=self.nf)/8
        e_weights[self.orphan_e] = self.we[self.orphan_e]
        b_weights[self.orphan_f] = self.wf[self.orphan_f]
        self.e_weights = e_weights
        self.b_weights = b_weights
        self.transfer_e = self.transfer(self.ce,(values/u[:,None]).T,self.ne)
        self.transfer_b = self.transfer(self.cb,(values*u[:,None]).T,self.nf)
        self.inverse_chi_curvature = self.u0**3/self.wv
        self.inverse_radial_curvature = self.u0/self.wv
        self.scalar_mass = self.wv/self.u0
        self.electric = LinearOperator((self.ne,self.ne),matvec=self.electric_hessian,dtype=float)
        self.preconditioner = LinearOperator((self.ne,self.ne),matvec=lambda x:self.we**2*x/self.e_weights,dtype=float)
        self.mass_defect = 0.

        # The ruler comes from stress, with no use of the electric or magnetic Hessian.
        second_moment = np.empty((self.nv,3,3))
        for i in range(3):
            for j in range(3):
                second_moment[:,i,j] = self.vertex_average(values[:,i]*values[:,j])
        stored = .5*(self.u0+1/self.u0-2)
        bulk = .5*self.u0*strength
        rho = bulk+stored
        pressure = (bulk-stored)[:,None,None]*np.eye(3)-self.u0[:,None,None]*second_moment
        self.rulers = (np.eye(3)-pressure)/(1+rho)[:,None,None]

    def vertex_average(self, values):
        return np.bincount(self.vertices,weights=values,minlength=self.nv)/(8*self.wv)

    def transfer(self, samples, data, count):
        return coo_matrix((data.ravel()/8,(samples,np.tile(self.vertices,3))),shape=(count,self.nv)).tocsr()

    def electric_hessian(self, momentum):
        displacement = self.inv_e*momentum
        record = self.inverse_chi_curvature*(self.transfer_e.T @ displacement)
        return self.inv_e*(self.e_weights*displacement-self.transfer_e @ record)

    def magnetic_hessian(self, flux):
        record = self.inverse_radial_curvature*(self.transfer_b.T @ flux)
        return self.b_weights*flux-self.transfer_b @ record

    def electric_mass(self, field):
        displacement, flag = cg(self.electric,field,rtol=2e-13,maxiter=120,M=self.preconditioner)
        assert flag == 0
        residual = np.linalg.norm(self.electric @ displacement-field)/max(np.linalg.norm(field),1e-30)
        self.mass_defect = max(self.mass_defect,float(residual))
        return displacement

    def scalar_completion(self, field):
        momentum = self.electric_mass(field)
        return self.d0_scaled @ ((self.d0_transpose @ momentum)/self.scalar_mass)

    def curl_stiffness(self, field):
        return self.d1_transpose @ self.magnetic_hessian(self.d1_scaled @ field)

    def laplacian(self, forms):
        return np.column_stack([self.electric_hessian(self.curl_stiffness(field))+self.scalar_completion(field)
                                for field in forms.T])

    def gauss(self):
        seed = np.zeros(self.nf)
        seed[self.cells.face_id[self.mesh.center,1]] = 1.
        momentum = self.d1_transpose @ seed
        marker = self.electric_hessian(momentum)
        recovered = self.electric_mass(marker)
        curl_action = self.curl_stiffness(marker)
        return [float(np.linalg.norm(self.d0_transpose @ field)*self.mesh.h/np.linalg.norm(field))
                for field in (recovered,curl_action)]


def square(mesh):
    a = mesh.incoming[mesh.center,0]
    b = mesh.center
    c = mesh.outgoing[b,2]
    d = mesh.outgoing[a,2]
    assert min(a,b,c,d)>=0 and mesh.incoming[c,0] == d
    return np.array([a,b,c,d])


def traceless(matrices):
    return matrices-(np.trace(matrices,axis1=-2,axis2=-1)/3)[...,None,None]*np.eye(3)


def extract(grid, vertices):
    mesh, cells = grid.mesh, grid.cells
    left = cells.edge_id[vertices]
    right = cells.edge_id[mesh.incoming[vertices],np.arange(3)]
    assert min(np.min(left),np.min(right)) >= 0

    def local(forms):
        return (forms[left]+forms[right])/2

    coordinates = cells.midpoints
    forms = np.eye(3)[cells.edge_axis]
    fixed = grid.laplacian(forms)
    affine = [grid.laplacian(coordinates[:,a,None]*forms) for a in range(3)]
    first = [local(affine[a]-coordinates[:,a,None]*fixed) for a in range(3)]
    second = np.empty((len(vertices),3,3))
    for a in range(3):
        for b in range(a,3):
            x, y = coordinates[:,a,None], coordinates[:,b,None]
            double = local(grid.laplacian(x*y*forms)-x*affine[b]-y*affine[a]+x*y*fixed)
            second[:,a,b] = second[:,b,a] = -np.trace(double,axis1=1,axis2=2)/6
    q = np.linalg.inv(second)
    assert np.min(np.linalg.eigvalsh(second))>0
    connection = .5*np.einsum('vja,avim->vjim',q,traceless(np.asarray(first)))
    return second, connection


def ruler_connection(grid, vertices):
    q = np.linalg.inv(grid.rulers)
    derivative = grid.mesh.gradient(q)[vertices]
    result = np.empty((len(vertices),3,3,3))
    for j in range(3):
        for i in range(3):
            lower = derivative[:,i,:,j]+derivative[:,j,:,i]-derivative[:,j,i,:]
            result[:,j,i] = .5*np.einsum('vma,va->vm',grid.rulers[vertices],lower)
    return result


def turn(path, connection, frame):
    transport = np.eye(3)
    for j, offset in enumerate(np.roll(path,-1,axis=0)-path):
        midpoint = (connection[j]+connection[(j+1)%len(path)])/2
        transport = expm(np.einsum('j,jim->im',offset,midpoint)) @ transport
    in_frame = np.linalg.solve(frame.T,transport @ frame.T)
    marker = in_frame @ SLOPE
    return float(np.arctan2(UP @ marker,SLOPE @ marker))


def run(counts):
    output = []
    for count in counts:
        grid = StaticResponse(Cubes.formed(seam.grow(count)))
        loop = square(grid.mesh)
        path = grid.mesh.x[loop]
        wave, connection = extract(grid,loop)
        rule = ruler_connection(grid,loop)
        inverse_ruler = grid.rulers[loop]
        values, vectors = np.linalg.eigh(inverse_ruler[0])
        frame = (vectors*values**-.5) @ vectors.T
        native_turn = turn(path,connection,frame)
        neutral_turn = turn(path,rule,frame)
        gauss = grid.gauss()
        center = int(np.flatnonzero(loop==grid.mesh.center)[0])
        result = {
            "n":count, "h":grid.mesh.h, "carrier_turn_radians":native_turn,
            "independent_ruler_turn_radians":neutral_turn,
            "carrier_turn_relative_error":float(abs(native_turn/neutral_turn-1)),
            "carrier_bxy":float(wave[center,0,1]),"ruler_bxy":float(inverse_ruler[center,0,1]),
            "max_inverse_metric_defect":float(np.max(np.abs(wave-inverse_ruler))),
            "relative_gauss_marker_and_acceleration":gauss,"max_electric_mass_residual":grid.mass_defect,
        }
        assert max(gauss)<1e-10 and grid.mass_defect<1e-11
        output.append(result)
        print(f"Recovered the flux-prepared connection on {count:,} formed records",file=sys.stderr,flush=True)
    if counts[-1] == 262144:
        fine = output[-1]
        assert fine["carrier_turn_relative_error"]<.16
        assert abs(fine["carrier_bxy"]-fine["ruler_bxy"])<.007
    return {"snapshot_flux_transport":output}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    counts = (4096,) if args.smoke else (4096,32768,262144)
    args.output.write_text(json.dumps(run(counts),indent=2)+"\n")


if __name__ == "__main__":
    main()
