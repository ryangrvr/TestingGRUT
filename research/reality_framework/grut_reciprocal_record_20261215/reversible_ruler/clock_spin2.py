"""Test the transverse stress response of the clock and field dictionaries."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np


SOURCE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SOURCE))
from grown_record import seam


I3 = np.eye(3)


def transverse_traceless(tensor, direction):
    unit = direction/np.linalg.norm(direction)
    projector = I3-np.outer(unit, unit)
    return projector @ tensor @ projector - .5*np.trace(projector @ tensor, axis1=-2,
                                                        axis2=-1)[..., None, None]*projector


def clock_replay(counts):
    probes = np.array([[1.4, 2.1, .7], [2.8, -.8, 1.1], [.9, 1.8, 2.7],
                       [.5, 0, 0], [0, 1.2, 0], [0, 0, 2.6]])
    displacement = np.array([.7-.15j, -.2+.3j, .6+.24j])
    data = []
    for count in counts:
        mesh = seam.grow(count)
        in_bulk = np.flatnonzero(mesh.full_mask)
        assert len(in_bulk) > 0
        largest = {"consistent_discrete_TT_fraction": 0., "continuum_projector_TT_fraction": 0.}
        for wavevector in probes:
            phase = np.exp(1j*(mesh.x @ wavevector))
            gradient = mesh.gradient(phase[:, None]*displacement)[in_bulk]
            strain = gradient+gradient.transpose(0, 2, 1)+(.13*phase[in_bulk, None, None])*I3
            scale = np.max(np.linalg.norm(strain, axis=(1, 2)))
            for name, k in (("consistent_discrete_TT_fraction", np.sin(mesh.h*wavevector)/mesh.h),
                            ("continuum_projector_TT_fraction", wavevector)):
                projected = transverse_traceless(strain, k)
                largest[name] = max(largest[name], float(np.max(np.linalg.norm(
                    projected, axis=(1, 2)))/scale))
        assert largest["consistent_discrete_TT_fraction"] < 5e-13
        data.append({"records": count, "interior_sites": len(in_bulk), "spacing": mesh.h, **largest})
        print(f"{count:,} records, maximum clock TT {largest['consistent_discrete_TT_fraction']:.3g}",
              file=sys.stderr, flush=True)
    return data


def linear_einstein(tensor, k):
    k2 = k @ k
    trace = np.trace(tensor)
    Ricci = (k2*tensor - np.outer(k, tensor @ k) - np.outer(tensor @ k, k)
             + trace*np.outer(k, k))/2
    return Ricci - np.trace(Ricci)*I3/2


def torsion_control():
    """Determine the spatial torsion invariant by local rotation redundancy."""
    matrix_units = [np.outer(i, a) for i in I3 for a in I3]
    rotations = [np.outer(I3[i], I3[j])-np.outer(I3[j], I3[i])
                 for i, j in ((0, 1), (1, 2), (2, 0))]
    coefficients = np.array([1., 2., -4.])/4

    def invariants(e, k):
        term = np.einsum("i,ja->aij", k, e)
        torsion = term-term.transpose(0, 2, 1)
        trace = np.einsum("iij->j", torsion)
        return np.array([np.sum(torsion**2), np.einsum("aij,jia->", torsion, torsion),
                         trace @ trace])

    generators = []
    for k in (I3[2], np.array([1., 2., 3.])):
        for rotation in rotations:
            for e in matrix_units:
                generators.append((invariants(e+rotation, k)-invariants(e-rotation, k))/4)
    constraints = np.array(generators)
    assert np.linalg.matrix_rank(constraints) == 2 and np.max(abs(constraints @ coefficients)) == 0
    rng = np.random.default_rng(3153)
    defect = 0.
    for _ in range(60):
        e = rng.normal(size=(3, 3))
        k = rng.normal(size=3)
        h = e+e.T
        defect = max(defect, abs(2*invariants(e, k) @ coefficients
                                 - np.sum(h*linear_einstein(h, k))))
    assert defect < 5e-13
    return {"local_rotation_constraints_rank": 2, "torsion_quadratic_coefficients": coefficients.tolist(),
            "two_derivative_potential_identity_maximum_error": float(defect)}


def independent_tensor_control():
    """Two linear first-class systems with identical constraints and distinct TT dynamics."""
    basis = np.array([np.outer(I3[i], I3[i]) for i in range(3)]+[
        (np.outer(I3[i], I3[j])+np.outer(I3[j], I3[i]))/np.sqrt(2.)
        for i, j in ((0, 1), (0, 2), (1, 2))])
    direction = np.array([1., -2., 4.])
    direction /= np.linalg.norm(direction)
    j = np.block([[np.zeros((6, 6)), np.eye(6)], [-np.eye(6), np.zeros((6, 6))]])
    trace = np.trace(basis, axis1=1, axis2=2)
    kinetic = np.eye(6)-.5*np.outer(trace, trace)
    data = []
    for magnitude in (.03, .06, .12, .24, .48):
        k = magnitude*direction
        k2 = k @ k
        scalar = np.einsum("aij,ij->a", basis, k2*I3-np.outer(k, k))
        divergence = (basis @ k).T
        constraints = np.block([[scalar[None, :], np.zeros((1, 6))],
                                [np.zeros((3, 6)), divergence]])
        poisson = np.max(abs(constraints @ j @ constraints.T))
        assert np.linalg.matrix_rank(constraints) == 4 and poisson < 1e-16
        einstein = np.einsum("aij,bij->ab", basis,
                             np.array([linear_einstein(h, k) for h in basis]))
        no_curvature = np.vstack((scalar, divergence))
        _, _, v = np.linalg.svd(no_curvature)
        tt = v[4:].T
        row = {"wave_number": magnitude, "first_class_bracket_error": float(poisson),
               "clock_only_TT_rank": 0, "independent_TT_pairs": tt.shape[1]}
        for label, stiffness in (("two_derivatives", 2*einstein),
                                 ("four_derivatives", 4*einstein @ einstein)):
            hessian = np.block([[stiffness, np.zeros((6, 6))],
                                [np.zeros((6, 6)), kinetic]])
            preserved = constraints @ j @ hessian
            prescribed = np.zeros_like(preserved)
            prescribed[0, 6:] = -k @ divergence
            error = np.max(abs(preserved-prescribed))
            assert error < 5e-16
            physical = tt.T @ stiffness @ tt
            poles = np.sqrt(np.linalg.eigvalsh(physical))
            row[label] = {"frequencies": poles.tolist(),
                          "static_unit_source_susceptibility": np.linalg.inv(physical).diagonal().tolist(),
                          "constraint_preservation_error": float(error)}
        data.append(row)
    return data


def polarizations(directions):
    axes = I3[np.argmin(abs(directions), axis=1)]
    first = np.cross(directions, axes)
    first /= np.linalg.norm(first, axis=1)[:, None]
    second = np.cross(directions, first)
    return np.stack((first, second), axis=1)


def shear_spectral_control():
    """Finite-volume Maxwell two-particle weight for two independent shear probes."""
    shear = np.zeros((2, 3, 3))
    shear[0, 0, 0], shear[0, 1, 1] = np.array([1., -1.])/np.sqrt(2.)
    shear[1, 0, 1] = shear[1, 1, 0] = 1/np.sqrt(2.)
    upper_edges = np.array([.05, .10, .20, .40])
    # Ordered momenta and the normalization defined in the report.
    continuum = (4*upper_edges**3/3+upper_edges**4+upper_edges**5/5)/(40*np.pi**2)
    data = []
    cutoff = 1+upper_edges[-1]
    for index in (8, 16, 32, 64):
        width = int(np.ceil(np.sqrt(cutoff**2-1)*index/2))
        half_length = int(np.ceil((cutoff-1)*index/2))
        transverse = np.arange(-width, width+1)
        axial = np.arange(-half_length, index+half_length+1)
        mesh = np.meshgrid(transverse, transverse, axial, indexing="ij")
        p = np.stack(mesh, axis=-1).reshape(-1, 3)/index
        q = np.array([0., 0., 1.])-p
        pnorm, qnorm = np.linalg.norm(p, axis=1), np.linalg.norm(q, axis=1)
        keep = (pnorm>0) & (qnorm>0) & (pnorm+qnorm<=cutoff+1e-13)
        p, q, pnorm, qnorm = p[keep], q[keep], pnorm[keep], qnorm[keep]
        pdir, qdir = p/pnorm[:, None], q/qnorm[:, None]
        pe, qe = polarizations(pdir), polarizations(qdir)
        pb, qb = np.cross(pdir[:, None, :], pe), np.cross(qdir[:, None, :], qe)
        electric = np.einsum("tij,nai,nbj->tnab", shear, pe, qe)
        magnetic = np.einsum("tij,nai,nbj->tnab", shear, pb, qb)
        weights = np.sum((electric+magnetic)**2, axis=(2, 3))*pnorm*qnorm/(2*np.pi*index)**3
        frequency = pnorm+qnorm
        at_pole = abs(frequency-1.) < 1e-13
        assert np.sum(at_pole) == index-1 and np.max(abs(weights[:, at_pole])) < 1e-32
        numerical = np.stack([np.sum(weights[:, frequency<=1.+edge+1e-13], axis=1)
                              for edge in upper_edges], axis=1)
        data.append({"box_length_over_2pi": index, "two_particle_pairs_at_exact_light_cone": int(np.sum(at_pole)),
                     "light_cone_weight": float(np.max(np.sum(weights[:, at_pole], axis=1))),
                     "integrated_weights_by_polarization": numerical.tolist(),
                     "ratios_to_infinite_volume": (numerical/continuum).tolist()})
    assert np.max(abs(np.array(data[-1]["ratios_to_infinite_volume"])-1)) < .06
    return {"total_wave_number": 1., "frequency_offsets": upper_edges.tolist(),
            "continuum_weights": continuum.tolist(), "boxes": data}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", nargs="+", type=int, default=(4096,32768,262144))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    outcomes = {"clock_gradients": clock_replay(args.counts), "independent_coframe_torsion": torsion_control(),
                "independent_spin_two_control": independent_tensor_control(),
                "free_photon_shear_spectrum": shear_spectral_control()}
    args.output.write_text(json.dumps(outcomes, indent=2)+"\n")


if __name__ == "__main__":
    main()
