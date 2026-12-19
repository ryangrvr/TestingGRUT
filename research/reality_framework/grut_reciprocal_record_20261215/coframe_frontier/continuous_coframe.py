"""An independent coframe control with gauge and matter stress on the same chart."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

PARENT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(PARENT / "reversible_ruler"), str(PARENT / "native_geometry")]
from clock_spin2 import linear_einstein
from native_band import load_cp12

EYE = np.eye(3)
INERTIA = 1.7
COFRAME_SPEED = 1.
ELECTRIC, MAGNETIC = 1.25, .8
MASS, HOP = 1.05, .73
PLUS = np.diag([1., -1., 0.])/np.sqrt(2.)
CROSS = (np.outer(EYE[0], EYE[1])+np.outer(EYE[1], EYE[0]))/np.sqrt(2.)
SYMMETRIC = np.array([np.outer(v, v) for v in EYE]+[
    (np.outer(EYE[i], EYE[j])+np.outer(EYE[j], EYE[i]))/np.sqrt(2.)
    for i, j in ((0, 1), (0, 2), (1, 2))])
TRACE = np.trace(SYMMETRIC, axis1=1, axis2=2)


def free_sector(side):
    """Fourier-dephased symbols of the local half-step staggered stencil."""
    b = np.eye(6)-.5*np.outer(TRACE, TRACE)
    frequency_error = residual = constraint_error = uncorrected_kinetic_defect = 0.
    dimension_min, dimension_max = 6, 0
    smallest = None
    values = np.fft.fftfreq(side)*2*np.pi
    for k in np.stack(np.meshgrid(values, values, values, indexing="ij"), axis=-1).reshape(-1,3):
        d = 2*np.sin(k/2)
        d2 = d@d
        if d2==0:
            continue
        curvature = np.einsum("aij,ij->a", SYMMETRIC, d2*EYE-np.outer(d,d))
        div = (SYMMETRIC @ d).T
        potential = 2*INERTIA*COFRAME_SPEED**2*np.einsum(
            "aij,bij->ab", SYMMETRIC, np.array([linear_einstein(t,d) for t in SYMMETRIC]))
        gauge = div.T
        constraint_error = max(constraint_error, float(np.max(abs(curvature@div.T))),
                               float(np.max(abs(div@potential))),
                               float(np.max(abs(curvature@b+d@div))))
        uncorrected_kinetic_defect = max(
            uncorrected_kinetic_defect, float(np.max(abs(curvature+d@div))))
        _, _, vectors = np.linalg.svd(np.vstack((curvature/d2, div/np.sqrt(d2))))
        p = vectors[4:].T
        rank = p.shape[1]
        dimension_min, dimension_max = min(dimension_min, rank), max(dimension_max, rank)
        kinetic = (p.T @ b @ p)/INERTIA
        projected = p.T @ potential @ p
        frequencies_squared = np.linalg.eigvalsh(projected)/INERTIA
        frequency_error = max(frequency_error, float(np.max(abs(frequencies_squared/(COFRAME_SPEED**2*d2)-1))))
        residual = max(residual, float(np.max(abs(kinetic-np.eye(2)/INERTIA))))
        if smallest is None or d2<smallest[0]-1e-10:
            smallest = (float(d2), frequencies_squared.tolist())
    assert dimension_min==dimension_max==2
    assert max(frequency_error, residual, constraint_error)<2e-12
    return {"side": side, "records": side**3, "physical_polarizations_every_nonzero_wave": dimension_min,
            "tested_nonzero_lattice_momenta": side**3-1, "quadratic_first_class_defect": constraint_error,
            "omitting_dewitt_trace_term_closure_defect": uncorrected_kinetic_defect,
            "frequency_squared_relative_error_in_lattice_symbol": frequency_error,
            "physical_energy_weighted_sum_each_polarization": 1/(2*INERTIA),
            "largest_f_sum_coefficient_defect": residual/2,
            "lowest_nonzero_frequencies": np.sqrt(smallest[1]).tolist(),
            "lowest_wave_continuum_speed_squared_ratio": smallest[0]/(2*np.pi/side)**2,
            "uniform_shape_potential_curvature": 0.}


def rotation_check():
    rng = np.random.default_rng(9374)
    metric_error = symplectic_error = 0.
    for _ in range(200):
        triad = EYE+rng.normal(scale=.07, size=(3,3))
        a, _ = np.linalg.qr(rng.normal(size=(3,3)))
        a[:, 0] *= np.linalg.det(a)
        q = triad.T @ triad
        metric_error = max(metric_error, float(np.max(abs((a @ triad).T @ (a @ triad)-q))))
        p = rng.normal(size=(3,3))
        p = (p+p.T)/2
        variation = rng.normal(size=(3,3))
        momentum = 2*triad@p
        q_variation = variation.T @ triad+triad.T @ variation
        symplectic_error = max(symplectic_error, abs(np.sum(momentum*variation)-np.sum(p*q_variation)),
                               float(np.max(abs(momentum@triad.T-triad@momentum.T))))
    assert max(metric_error, symplectic_error)<1e-13
    return {"configurations": 200, "local_SO3_gram_defect": metric_error,
            "rotation_constraint_and_canonical_one_form_defect": symplectic_error}


def phased_difference(momentum):
    return np.exp(1j*np.asarray(momentum))-1


def spectral_upper(metric, wave):
    values, vectors = np.linalg.eigh(metric)
    root = (vectors*values**-.5) @ vectors.T
    incidence = HOP*root @ phased_difference(wave)
    matrix = np.zeros((4,4), complex)
    matrix[0, 0] = 2*MASS
    matrix[1:, 0] = incidence
    matrix[0, 1:] = incidence.conj()
    return np.linalg.eigvalsh(matrix)[-1]


def magnetic_poles(metric, k):
    kx, ky, kz = 2*np.sin(k/2)
    curl = np.array([[0.,-kz,ky],[kz,0.,-kx],[-ky,kx,0.]])
    hodge = metric/np.sqrt(np.linalg.det(metric))
    a, u = np.linalg.eigh(ELECTRIC*hodge)
    to_canonical = (u*np.sqrt(a)) @ u.T
    symbol = to_canonical @ curl.T @ (MAGNETIC*hodge) @ curl @ to_canonical
    return np.linalg.eigvalsh(symbol)[-2:]


def independent_calibration(side):
    result = []
    step = 2e-5
    for mark in (PLUS, CROSS):
        momentum = [1,0,1] if mark is PLUS else [1,1,1]
        k = np.array(momentum)*(2*np.pi/side)
        z = phased_difference(k)
        d = 2*np.sin(k/2)
        mass_denominator = np.sqrt(MASS*MASS+HOP**2*np.vdot(z,z).real)
        high, low = EYE+step*mark, EYE-step*mark
        matter = (spectral_upper(high,k)-spectral_upper(low,k))/(2*step)
        deformed = (spectral_upper(EYE+1.25*step*mark,k)
                    -spectral_upper(EYE-1.25*step*mark,k))/(2*step)
        expected = -HOP**2*np.vdot(z, mark@z).real/(2*mass_denominator)
        optical = (magnetic_poles(high,k)-magnetic_poles(low,k))/(2*step)
        target = -ELECTRIC*MAGNETIC*d @ mark @ d
        axis_only = (spectral_upper(np.diag(np.diag(high)),k)
                     -spectral_upper(np.diag(np.diag(low)),k))/(2*step)
        result.append({"stress_component": "cross" if mark is CROSS else "plus",
                       "sampled_integer_momentum": momentum,
                       "matter_energy_shear": float(matter), "independent_matter_stress_from_flat_band": float(expected),
                       "different_physical_matter_metric_response_ratio": float(deformed/matter),
                       "magnetic_squared_pole_shear": optical.tolist(),
                       "ruler_predicted_squared_pole_shear": float(target),
                       "axial_only_matter_shear_control": float(axis_only),
                       "largest_absolute_derivative_defect": float(max(abs(matter-expected), np.max(abs(optical-target))))})
        assert result[-1]["largest_absolute_derivative_defect"]<2e-9
    return {"side": side, "source_calibration": result}


def native_flat(model):
    """Verify the zero-deformation incidence against the actual pinned support conventions."""
    side = 4
    size = side**3
    coords = np.indices((side,)*3).reshape(3,-1).T
    edges = set()
    for axis in range(3):
        targets = np.ravel_multi_index(((coords+EYE[axis].astype(int))%side).T,(side,)*3)
        edges.update(tuple(sorted((i,int(j)))) for i,j in enumerate(targets))
    from itertools import combinations
    mask = sum(1 << p for p,e in enumerate(combinations(range(size),2)) if e in edges)
    _, present, incidence, *_ = model.setup(size, mask)
    probes = []
    for mode in ([1,0,0], [1,1,1], [1,2,0]):
        k = 2*np.pi*np.array(mode)/side
        vector = np.exp(1j*(coords@k))/np.sqrt(size)
        square = float(np.vdot(incidence.T@vector,incidence.T@vector).real)
        target = float(np.vdot(phased_difference(k),phased_difference(k)).real)
        assert abs(square-target)<1e-12
        probes.append({"mode": mode, "native_incidence_norm_squared": square,
                       "analytic_lattice_symbol": target})
    return {"side": side, "active_bonds": len(present), "momenta": probes}


def fixed_flux_shape_control():
    """Uniform volume-preserving shear on a held torus with fixed flux sectors."""
    eigen, axes = np.linalg.eigh(CROSS)
    level = .37
    step = 1e-3
    records = []
    for direction, expected in ((0,MAGNETIC*level**2/4), (2,0.)):
        load = level*EYE[direction]

        def energy(shape):
            q = (axes*np.exp(shape*eigen)) @ axes.T
            return MAGNETIC*(load @ q @ load)/(2*np.sqrt(np.linalg.det(q)))

        measured = (energy(step)+energy(-step)-2*energy(0.))/step**2
        assert abs(measured-expected)<2e-9
        records.append({"fixed_flux_axis": direction, "unit_volume_shape_energy_curvature": float(measured),
                        "analytic_curvature": float(expected),
                        "held_uniform_shape_frequency_squared": float(expected/INERTIA)})
    return {"flux_density": level, "volume_preserving_cross_shear": records}


class LoadedMode:
    """One TT mode, the held CP-12 one-particle band, and a Gaussian gauge field."""
    def __init__(self, side, mark):
        self.side = side
        self.mark = mark
        self.k = 2*np.pi/side
        self.omega2 = (2*COFRAME_SPEED*np.sin(self.k/2))**2
        self.phase = np.sqrt(2/side)*np.cos(self.k*np.arange(side))
        self.eigenvalues, self.axes = np.linalg.eigh(mark)
        self.y_wave = self.k if mark is CROSS else 0.
        self.xy = phased_difference([self.k, self.y_wave])
        self.filling = .12

    def gradient(self, wave):
        return np.stack((self.xy[0]*wave, self.xy[1]*wave, np.roll(wave,-1)-wave), axis=1)

    def adjoint(self, field):
        return (self.xy[0].conj()*field[:,0]+self.xy[1].conj()*field[:,1]
                +np.roll(field[:,2],1)-field[:,2])

    @staticmethod
    def curl(field):
        derivative = np.roll(field,-1,axis=0)-field
        return derivative[:,[1,0]]*[-1,1]

    @staticmethod
    def curl_adjoint(load):
        derivative = np.roll(load,1,axis=0)-load
        return derivative[:,[1,0]]*[1,-1]

    def matrices(self, coordinate):
        shear = self.phase[:,None]*self.eigenvalues
        q = 1+coordinate*shear
        assert q.min()>.7
        inverse_sqrt = q**-.5
        derivative_root = -.5*shear*q**-1.5
        root = np.einsum("ia,na,ja->nij", self.axes, inverse_sqrt, self.axes)
        root_derivative = np.einsum("ia,na,ja->nij", self.axes, derivative_root, self.axes)
        determinant_sqrt = np.sqrt(np.prod(q,axis=1))
        spatial = q/determinant_sqrt[:,None]
        ratio = np.sum(shear/q,axis=1)
        spatial_derivative = shear/determinant_sqrt[:,None]-.5*spatial*ratio[:,None]
        hodge = np.einsum("ia,na,ja->nij",self.axes[:2],spatial,self.axes[:2])
        hodge_derivative = np.einsum("ia,na,ja->nij",self.axes[:2],spatial_derivative,self.axes[:2])
        return root, root_derivative, hodge, hodge_derivative

    def decode(self, raw):
        n = self.side
        particles = raw[2:2+4*n]+1j*raw[2+4*n:2+8*n]
        return (raw[0], raw[1], particles[:n], particles[n:].reshape(n,3),
                raw[2+8*n:2+10*n].reshape(n,2), raw[2+10*n:].reshape(n,2))

    def force_and_energy(self, raw):
        coordinate, momentum, vertex, bond, a, electric = self.decode(raw)
        root, root_prime, hodge, hodge_prime = self.matrices(coordinate)
        gradient = self.gradient(vertex)
        through = np.einsum("nij,nj->ni",root,gradient)
        b = self.curl(a)
        dm = 2*self.filling*HOP*np.vdot(bond,np.einsum("nij,nj->ni",root_prime,gradient)).real
        dg = (ELECTRIC*np.einsum("ni,nij,nj->",electric,hodge_prime,electric)
              +MAGNETIC*np.einsum("ni,nij,nj->",b,hodge_prime,b))/2
        hm = self.filling*(2*MASS*np.vdot(vertex,vertex).real+2*HOP*np.vdot(bond,through).real)
        hg = (ELECTRIC*np.einsum("ni,nij,nj->",electric,hodge,electric)
              +MAGNETIC*np.einsum("ni,nij,nj->",b,hodge,b))/2
        hf = momentum**2/(2*INERTIA)+INERTIA*self.omega2*coordinate**2/2
        return -dm, -dg, hm+hg+hf

    def rhs(self, time, raw):
        coordinate, momentum, vertex, bond, a, electric = self.decode(raw)
        root, _, hodge, _ = self.matrices(coordinate)
        through = np.einsum("nij,nj->ni",root,self.gradient(vertex))
        ret = np.einsum("nij,nj->ni",root,bond)
        matter = -1j*np.r_[2*MASS*vertex+HOP*self.adjoint(ret), HOP*through.ravel()]
        da = ELECTRIC*np.einsum("nij,nj->ni",hodge,electric)
        de = -MAGNETIC*self.curl_adjoint(np.einsum("nij,nj->ni",hodge,self.curl(a)))
        matter_force, flux_force, _ = self.force_and_energy(raw)
        return np.r_[momentum/INERTIA, -INERTIA*self.omega2*coordinate+matter_force+flux_force,
                     matter.real, matter.imag, da.ravel(), de.ravel()]

    def initial(self):
        n = self.side
        x = self.k*np.arange(n)
        states = []
        for j in (0,1):
            z = phased_difference([self.k,self.y_wave,self.k*j])
            energy = MASS+np.sqrt(MASS**2+HOP**2*np.vdot(z,z).real)
            v = np.exp(1j*j*x)/np.sqrt(n*(1+(HOP/energy)**2*np.vdot(z,z).real))
            states.append(np.r_[v, (v[:,None]*HOP*z/energy).ravel()])
        particles = (states[0]+states[1])/np.sqrt(2.)
        a = np.column_stack((.07*np.cos(x), .09*np.cos(2*x)))
        electric = np.column_stack((.065*np.cos(x), .04*np.cos(2*x)))
        if self.mark is PLUS:
            a[:,0] += .034*np.cos(2*x)
            electric[:,0] += .027*np.cos(2*x)
        return np.r_[np.zeros(2), particles.real, particles.imag, a.ravel(), electric.ravel()]

    def replay(self):
        start = self.initial()
        _, _, vertex, bond, a, electric = self.decode(start)
        shear_m = self.mark*self.phase[:,None,None]
        predicted_m = self.filling*HOP*np.vdot(
            bond, np.einsum("nij,nj->ni",shear_m,self.gradient(vertex))).real
        b = self.curl(a)
        predicted_g = -.5*(ELECTRIC*np.einsum("ni,nij,nj->",electric,shear_m[:,:2,:2],electric)
                            +MAGNETIC*np.einsum("ni,nij,nj->",b,shear_m[:,:2,:2],b))
        initial_m, initial_g, energy = self.force_and_energy(start)
        assert abs(predicted_m-initial_m)<1e-14 and abs(predicted_g-initial_g)<1e-14
        on = start.copy()
        off = start.copy()
        on[0], off[0] = 2e-5, -2e-5
        positive = self.force_and_energy(on)[2]
        negative = self.force_and_energy(off)[2]
        # Free coframe energy is even in the displacement.
        defect = float(abs((negative-positive)/4e-5-initial_m-initial_g))
        assert defect<2e-10
        short = 1e-5
        sol = solve_ivp(self.rhs,(0.,12.),start,t_eval=np.r_[0.,short,np.linspace(.04,12.,301)],
                        method="DOP853",rtol=2e-11,atol=2e-13)
        assert sol.success
        energy_error = max(abs(self.force_and_energy(state)[2]-energy) for state in sol.y.T)
        assert energy_error<1e-10
        return {"side": self.side, "polarization": "plus" if self.mark is PLUS else "cross",
                "initial_matter_force": float(initial_m),
                "initial_magnetic_and_electric_force": float(initial_g),
                "combined_energy_virtual_work_discrepancy": defect,
                "initial_metric_acceleration_from_stress": float((predicted_m+predicted_g)/INERTIA),
                "initial_metric_acceleration_from_trajectory": float(2*sol.y[0,1]/short**2),
                "largest_canonical_metric_displacement": float(np.max(abs(sol.y[0]))),
                "maximum_closed_total_energy_error": float(energy_error)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cp12-model", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    native = load_cp12(args.cp12_model)
    results = {"rotation": rotation_check(), "pinned_flat_incidence": native_flat(native),
               "vacuum_spectra": [free_sector(side) for side in (4,8,16)],
               "independent_stress_calibrations": [independent_calibration(side) for side in (4,8,16)],
               "fixed_flux_uniform_shape_control": fixed_flux_shape_control(),
               "closed_single_tensor_mode": [LoadedMode(8, mark).replay() for mark in (PLUS,CROSS)]}
    args.output.write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":
    main()
