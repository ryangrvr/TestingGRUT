"""Compare the determinant's carrier modes and independently varied rulers."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import LinearOperator


SOURCE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(SOURCE), str(SOURCE / "microscopic_closure")]
from graph_transport import StaticResponse, extract, potential, ruler_connection, square, turn
from grown_record import Cubes, seam
from magnetic_completion import density
from nonlinear_graph import NonlinearGraph
from tilted_graph import TiltedFlux


SCALE_SQUARED = 2.
INERTIA = 2.
TILT = np.array([1., -1., 0.])/np.sqrt(6.)


def derivative_terms(radius, induction_squared):
    u = np.exp(radius)
    tension = np.cosh(radius)
    load = induction_squared/SCALE_SQUARED
    root = np.sqrt(tension*tension+tension*u*load)
    first = 2*tension*np.sinh(radius)+u*u*load
    second = 2*(tension*tension+np.sinh(radius)**2)+2*u*u*load
    return u, tension, load, root, first, second


def stencil_mass(ports, vector, diagonal, rank_one, coverage):
    count = len(coverage)
    weights = diagonal[None, :] + rank_one[None, :]*vector**2
    summed = np.bincount(np.concatenate(ports), weights=weights.ravel()/8, minlength=count)
    empty = summed == 0
    summed[empty] = coverage[empty]
    mass = diags(summed, format="csr")
    for i in range(3):
        for j in range(i+1,3):
            cross = rank_one*vector[i]*vector[j]
            active = cross != 0
            if np.any(active):
                arm = coo_matrix((cross[active]/8, (ports[i][active], ports[j][active])),
                                 shape=(count,count)).tocsr()
                mass += arm+arm.T
    return mass


class DeterminantOptics(StaticResponse):
    def __init__(self, cells, homogeneous_flux=None):
        NonlinearGraph.__init__(self,cells)
        self.h = self.mesh.h
        if homogeneous_flux is None:
            magnetic = self.d1_scaled @ potential(cells)
            field = magnetic[np.asarray(self.face)]
        else:
            field = np.broadcast_to(homogeneous_flux[:,None], (3,len(self.vertices)))
        field_squared = np.sum(field*field,axis=0)
        radius = -.25*np.log1p(2*self.vertex_average(field_squared)/SCALE_SQUARED)
        for _ in range(12):
            u, tension, a, root, first, second = derivative_terms(radius[self.vertices],field_squared)
            force = self.vertex_average(first/(2*root))
            curvature = self.vertex_average(second/(2*root)-first**2/(4*root**3))
            correction = np.divide(force,curvature,out=np.zeros_like(force),where=curvature>0)
            radius -= np.clip(correction,-.2,.2)
            if np.max(abs(correction))<2e-14:
                break
        u, tension, a, root, first, second = derivative_terms(radius[self.vertices],field_squared)
        self.max_balance_error = float(np.max(abs(self.vertex_average(first/(2*root)))))
        assert self.max_balance_error < 1e-11
        self.local_u = np.exp(radius)
        self.chi_stiffness = SCALE_SQUARED*self.wv*self.vertex_average((2*tension/u+a+2*tension*a/u)/(2*root))
        self.radial_stiffness = SCALE_SQUARED*self.wv*self.vertex_average(second/(2*root)-first**2/(4*root**3))
        self.inverse_chi_curvature = np.divide(1.,self.chi_stiffness,out=np.zeros_like(self.wv),where=self.chi_stiffness>0)
        self.inverse_radial_curvature = np.divide(1.,self.radial_stiffness,out=np.zeros_like(self.wv),where=self.radial_stiffness>0)
        self.transfer_e = self.transfer(self.ce,-tension/(u*root)*field,self.ne)
        self.transfer_b = self.transfer(self.cb,(u*u/root-tension*u*first/(2*root**3))*field,self.nf)
        self.mass_e = stencil_mass(self.edge,field,(tension/u+a)/root,-1/(SCALE_SQUARED*root),self.we)
        self.mass_b = stencil_mass(self.face,field,tension*u/root,-(tension*u)**2/(SCALE_SQUARED*root**3),self.wf)
        self.e_weights = self.mass_e.diagonal()
        self.electric = LinearOperator((self.ne,self.ne),matvec=self.electric_hessian,dtype=float)
        self.preconditioner = LinearOperator((self.ne,self.ne),matvec=lambda x:self.we**2*x/self.e_weights,dtype=float)
        self.mass_defect = 0.
        self.rulers = np.empty((self.nv,3,3))
        self.local_born_infeld = np.empty_like(self.rulers)
        # A neutral ruler varies dZ in the action, independently of the gauge Hessian.
        time_weight = self.vertex_average(root)
        transverse = tension/(tension+u*a)
        open_one = u/(SCALE_SQUARED*(tension+u*a))
        for i in range(3):
            for j in range(3):
                pair = field[i]*field[j]
                numerator = self.vertex_average(root*(transverse*(i==j)+open_one*pair))
                self.rulers[:,i,j] = np.divide(numerator,time_weight,out=np.full(self.nv,float(i==j)),
                                               where=time_weight>0)
                # Continuum target read independently from eliminated Born–Infeld.
                coefficient = self.vertex_average(((i==j)+pair)/(1+field_squared))
                coefficient[time_weight == 0] = float(i==j)
                self.local_born_infeld[:,i,j] = coefficient
        self.set_limit(True)
        if homogeneous_flux is not None:
            self.record_neutral_mass = float(INERTIA*root[0]/tension[0])
            self.record_gradient_mass = stencil_mass(
                self.edge,field,self.record_neutral_mass*transverse,
                self.record_neutral_mass*open_one,self.we)
            # Account for the convention that an unscaled per-node record momentum is read.
            self.gap_u = float(u[0])

    def set_limit(self, relaxed):
        self.relaxed = relaxed
        # Scalar gauge completion uses the principal electric density of the carrier.
        self.scalar_mass = self.wv*self.local_u**-2 if relaxed else self.wv

    def electric_hessian(self, momentum):
        displacement = self.inv_e*momentum
        electric = self.mass_e @ displacement
        if self.relaxed:
            electric -= self.transfer_e @ (self.inverse_chi_curvature*(self.transfer_e.T @ displacement))
        return self.inv_e*electric

    def magnetic_hessian(self, flux):
        load = self.mass_b @ flux
        if self.relaxed:
            load -= self.transfer_b @ (self.inverse_radial_curvature*(self.transfer_b.T @ flux))
        return load

    def linear(self, a, d, r, chi, pr, pc):
        flux = self.d1_scaled @ a
        electric = self.inv_e*(self.mass_e @ d+self.transfer_e @ chi)
        magnetic = self.mass_b @ flux+self.transfer_b @ r
        radial_gradient = self.d0_transpose @ (self.record_gradient_mass @ (self.d0_scaled @ r))
        angle_gradient = self.d0_transpose @ (self.record_gradient_mass @ (self.d0_scaled @ chi))
        return (
            electric,-self.inv_e*(self.d1_transpose @ magnetic),
            pr/self.record_neutral_mass,self.gap_u**2*pc/self.record_neutral_mass,
            -self.inv_v*(self.radial_stiffness*r+self.transfer_b.T @ flux+radial_gradient),
            -self.inv_v*(self.chi_stiffness*chi+self.transfer_e.T @ d+angle_gradient/self.gap_u**2),
        )

    central_poles = TiltedFlux.central_poles


def unit_field_blocks(k):
    # Dimensionless b_det=I=1 here gives the same matched units as b_det^2=I=2.
    b = 1/np.sqrt(2.)
    p = np.sqrt(1+2*b*b)
    energy = (1+p)/2
    kinetic = 1/np.sqrt(p)
    gradient = k*k/np.sqrt(p)
    radial = np.diag([k*k/p**2,p/energy+gradient,p,kinetic])
    radial[0,1] = radial[1,0] = b*k/(p*energy)
    angle = np.diag([k*k/p,energy+gradient,1.,kinetic])
    angle[1,2] = angle[2,1] = -b/np.sqrt(p)
    return (radial,angle), b, p


def homogeneous_response():
    symplectic = np.block([[np.zeros((2,2)),np.eye(2)],[-np.eye(2),np.zeros((2,2))]])
    output = []
    for k in (.001,.025,1.,8.,128.,2048.):
        blocks,b,p = unit_field_blocks(k)
        modes = []
        for pol,quad in enumerate(blocks):
            gen = symplectic @ quad
            root = np.linalg.eigvals(gen)
            frequency = np.sort(root.imag[root.imag>0])
            assert len(frequency)==2 and np.max(abs(root.real))<1e-8
            lam = frequency**2
            projector = (gen @ gen+lam[0]*np.eye(4))/(lam[0]-lam[1])
            high = (gen @ projector)[0,2]/gen[0,2]
            times = np.linspace(0.,4.,73)/(1+k)
            predicted = (1-high)*np.sin(times*frequency[0])/frequency[0]+high*np.sin(times*frequency[1])/frequency[1]
            impulse = np.array([expm(t*gen)[0,2]/gen[0,2] for t in times])
            check = float(np.max(abs(predicted-impulse)))
            assert 0<high<1 and check<2e-11
            row = {"electric_polarization": ("perpendicular","in plane")[pol],
                   "frequencies_over_gap": frequency.tolist(), "upper_coordinate_impulse_weight": float(high),
                   "direct_impulse_defect": check, "light_speed_squared": float(lam[0]/k**2)}
            if k == 1.:
                u = 1/np.sqrt(p)
                def energy(point):
                    a,q,d,momentum = point
                    picture_d = np.array([0.,d,0.]) if pol==0 else np.array([0.,0.,d])
                    picture_b = np.array([0.,0.,b+k*a]) if pol==0 else np.array([0.,-k*a,b])
                    r = np.log(u)+(q if pol==0 else 0.)
                    c = 0. if pol==0 else q*u
                    return density(picture_d,picture_b,r,c)+.5*(momentum**2+k*k*q*q)/np.sqrt(p)
                axes = 1e-4*np.eye(4)
                direct = np.empty((4,4))
                for i in range(4):
                    for j in range(4):
                        x,y = axes[i],axes[j]
                        direct[i,j] = (energy(x+y)-energy(x-y)-energy(y-x)+energy(-x-y))/4e-8
                row["direct_hessian_error"] = float(np.max(abs(direct-quad)))
                assert row["direct_hessian_error"] < 2e-7
            modes.append(row)
        output.append({"k_over_gap": k,"modes":modes})
    return output


def angled_group_velocity():
    """Check the two polarization blocks and velocities in the open metric."""
    symplectic = np.block([[np.zeros((2,2)),np.eye(2)],[-np.eye(2),np.zeros((2,2))]])
    defect = 0.
    velocity_identity = 0.
    maximum = 0.
    tests = 0
    for induction in (.05,.6,1.,5.,20.,100.):
        field = induction/np.sqrt(2.)
        p = np.hypot(1.,induction)
        energy = (1+p)/2
        root_p = np.sqrt(p)
        for angle in (0.,.2,.7,np.pi/2):
            for k in (.01,.4,1.,13.,128.):
                across,along = k*np.sin(angle),k*np.cos(angle)
                ray_k = across/root_p
                x = ray_k**2+along**2
                radial = np.diag([x/p,p/energy+root_p*x,p,1/root_p])
                radial[0,1] = radial[1,0] = field*across/(p*energy)
                axial = np.diag([k*k/p,energy+root_p*x,p*x/(k*k),1/root_p])
                axial[1,2] = axial[2,1] = -field*across/(root_p*k)
                for block,mass_squared in ((radial,root_p/energy),(axial,energy/root_p)):
                    d = mass_squared*(1-1/p)
                    s = np.sqrt(mass_squared**2+4*d*ray_k**2)
                    w = mass_squared/s
                    numeric = np.linalg.eigvals(symplectic@block)
                    measured = np.sort(numeric.imag[numeric.imag>0])**2
                    assert len(measured)==2 and np.max(abs(numeric.real))<2e-8
                    expected = x+.5*(mass_squared+np.array([-s,s]))
                    relative = np.max(abs(measured-expected))/max(1.,expected[-1])
                    defect = max(defect,float(relative))
                    for sign, pole in zip((-1,1),expected):
                        numerator = along**2+(ray_k*(1+sign*d/s))**2
                        margin = (1+sign*w)*(mass_squared/2-d*(1-sign*w)/4)
                        check = abs(pole-numerator-margin)/max(1.,pole)
                        velocity_identity = max(velocity_identity,float(check))
                        maximum = max(maximum,float(numerator/pole))
                        assert pole > 0 and margin >= 0
                    tests += 1
    assert max(defect,velocity_identity) < 2e-11 and maximum <= 1+2e-11
    return {"polarized_blocks_checked":tests,"relative_squared_pole_error":defect,
            "open_metric_group_speed_identity_error":velocity_identity,
            "largest_sample_squared_group_speed_in_open_metric":maximum}


def ruler_cone_angle(grid, paths, vertices, dependence):
    present = grid.rulers
    grid.rulers = dependence
    matrices = dependence[vertices]
    w,v = np.linalg.eigh(matrices[0])
    frame = (v*w**-.5) @ v.T
    outcome = turn(paths,ruler_connection(grid,vertices),frame)
    grid.rulers = present
    return outcome,frame


def loop_readout(grid):
    sites = square(grid.mesh)
    paths = grid.mesh.x[sites]
    slot = int(np.flatnonzero(sites==grid.mesh.center)[0])
    ruler_turn,ruler_frame = ruler_cone_angle(grid,paths,sites,grid.rulers)
    bi_turn,bi_frame = ruler_cone_angle(grid,paths,sites,grid.local_born_infeld)
    outcomes = []
    for relaxed in (False,True):
        grid.set_limit(relaxed)
        inverse,connection = extract(grid,sites)
        native_turn = turn(paths,connection,ruler_frame)
        calibrated_turn = turn(paths,connection,bi_frame if relaxed else ruler_frame)
        gauss = grid.gauss()
        assert max(gauss)<1e-10 and grid.mass_defect<1e-11
        outcomes.append({"record_response": "adiabatic" if relaxed else "clamped",
                         "carrier_turn_in_ruler_frame": native_turn,
                         "carrier_turn_in_own_reference_frame": calibrated_turn,
                         "ruler_turn": ruler_turn,"born_infeld_reference_turn": bi_turn,
                         "relative_turn_defect_from_ruler": abs(native_turn/ruler_turn-1),
                         "relative_defect_from_own_connection": abs(calibrated_turn/(bi_turn if relaxed else ruler_turn)-1),
                         "carrier_xy": float(inverse[slot,0,1]), "ruler_xy": float(grid.rulers[grid.mesh.center,0,1]),
                         "born_infeld_xy": float(grid.local_born_infeld[grid.mesh.center,0,1]),
                         "relative_gauss": gauss})
    return outcomes


def diagonal_readout(grid):
    mesh = grid.mesh
    basis = [np.array([1.,sign,0.])/np.sqrt(2.) for sign in (1,-1)]
    center = mesh.center
    stiffness = []
    for direction in basis:
        test = np.cos(mesh.x @ direction)
        gradients = grid.d0_scaled @ test
        flux = (gradients[np.asarray(grid.edge)].T @ grid.rulers[center]).T
        weight = np.bincount(grid.ce,weights=flux.ravel()/8,minlength=grid.ne)
        stiffness.append(float((grid.d0_transpose @ weight)[center]/grid.wv[center]))
    modes = []
    for k in (.025,1.):
        poles = [grid.central_poles(k,sign) for sign in (1,-1)]
        modes.append({"k": k, "poles_squared": [a.tolist() for a,_ in poles],
                      "max_relative_gauss": max(g for _,g in poles),
                      "light_directional_shear": ((poles[0][0][:2]-poles[1][0][:2])/k**2).tolist()})
    return {"ruler_modes_squared_at_k_one": stiffness,"ruler_shear":stiffness[0]-stiffness[1],
            "ruler_infinite_refinement_shear": float(basis[0]@grid.rulers[center]@basis[0]-basis[1]@grid.rulers[center]@basis[1]),
            "live_carrier":modes}


def replay(counts):
    result = []
    for n in counts:
        mesh = seam.grow(n)
        cells = Cubes.formed(mesh)
        grid = DeterminantOptics(cells)
        record = {"records":n, "h":mesh.h, "max_static_record_force":grid.max_balance_error,
                  "center_loop":loop_readout(grid), "largest_electric_solve_residual":grid.mass_defect}
        del grid
        record["diagonals"] = diagonal_readout(DeterminantOptics(cells,TILT))
        result.append(record)
        print(n,record["center_loop"],record["diagonals"]["ruler_shear"],flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", nargs="+", type=int, default=(4096,32768,262144))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = {"homogeneous_unit_flux":homogeneous_response(),
              "oblique_magnetic_group_velocity":angled_group_velocity(),"graph":replay(args.counts)}
    args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
