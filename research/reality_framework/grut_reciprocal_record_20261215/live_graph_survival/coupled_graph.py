"""Exact CP-12 live-graph survival and energy-weighted shear response."""

import argparse
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh, expm_multiply, svds


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "native_geometry"))
from native_band import load_cp12


SQUARE = [0, 1, 2, 3]
SQUARE_EDGES = {(0, 1), (1, 2), (2, 3), (0, 3)}
TIMES = (0., .5, 1., 2., 4., 8., 16., 32.)


class Family:
    def __init__(self, model, count, active, cutoff):
        self.model = model
        self.count, self.active, self.cutoff = count, active, cutoff
        self.edges = list(combinations(range(count), 2))
        self.slots = len(self.edges)
        self.reference = sum(1 << label for label, edge in enumerate(self.edges) if edge in SQUARE_EDGES)
        geometry, self.states, self.lookup, degrees = model.build(count, active, cutoff)
        self.mask = np.array([state[0] for state in self.states])
        self.distance = np.array([active-(state[0] & self.reference).bit_count() for state in self.states])
        self.placed = np.flatnonzero(self.mask==self.reference)
        self.elsewhere = np.flatnonzero(self.mask!=self.reference)
        self.layers = [np.flatnonzero(self.distance==d) for d in range(1+max(self.distance))]
        self.vertex = np.array([(state[1] & ((1 << count)-1)).bit_count() for state in self.states])
        self.electric = np.array([sum(e*e for e in state[2])/2 for state in self.states])
        coo = geometry.tocoo()
        different = self.mask[coo.row]!=self.mask[coo.col]
        outside_diag = coo.row!=coo.col
        self.hop = csr_matrix((coo.data[outside_diag & ~different]/model.HOP,
                               (coo.row[outside_diag & ~different], coo.col[outside_diag & ~different])),
                              shape=geometry.shape)
        self.rewire = csr_matrix((coo.data[different]/model.GAMMA,
                                  (coo.row[different], coo.col[different])), shape=geometry.shape)
        self.rewire += diags(degrees/self.slots, format="csr")
        self.forced = np.array([sum(bool(state[2][2*e] or state[2][2*e+1]
                                         or not (state[1] >> (count+e) & 1))
                                    for e in range(self.slots)) for state in self.states])
        expected_degree = (self.active-self.forced)*(self.slots-self.active)
        assert np.array_equal(degrees, expected_degree)
        rebuilt = self.matrix(model.HOP, model.ELECTRIC, model.GAMMA)
        defect = np.max(abs((geometry-rebuilt).data), initial=0.)
        assert defect<7e-14

    def matrix(self, hop, electric, rewire):
        onsite = self.model.COST*self.active+2*self.model.MASS*self.vertex+electric*self.electric
        return diags(onsite, format="csr")+hop*self.hop+rewire*self.rewire

    def initial(self, flux):
        state = (self.reference, ((1 << self.slots)-1) << self.count, (0,)*(2*self.slots))
        for _ in range(flux):
            state = self.model.wilson_vector(self.count, SQUARE, state)
        psi = np.zeros(len(self.states))
        psi[self.lookup[state]] = 1
        return psi

    def shape_weights(self):
        positions = np.array([[0.,0.,0.], [1.,.2,.3], [.8,1.1,0.], [-.3,.6,.35], [.4,-.6,.9]])
        start, end = np.array(self.edges).T
        direction = positions[end]-positions[start]
        direction /= np.linalg.norm(direction, axis=1)[:, None]
        chosen = np.array([bool(self.reference >> e & 1) for e in range(self.slots)])
        u, v = direction[chosen, 0], direction[chosen, 1]
        sources = np.column_stack((u*u-v*v, 2*u*v))
        sources -= np.mean(sources, axis=0)
        assert np.linalg.matrix_rank(sources)==2
        weights = np.zeros((self.slots, 2))
        weights[chosen] = np.linalg.qr(sources)[0]
        diagonal = np.column_stack([(self.mask >> e) & 1 for e in range(self.slots)]) @ weights
        return diagonal

    def eta(self, rewire):
        return rewire*np.sqrt(self.active*(self.slots-self.active))/self.slots


def spectral_response(family, hop, electric, rewire):
    matrix = family.matrix(hop, electric, rewire)
    size = len(family.states)
    ident = np.random.default_rng(5192).normal(size=size)
    eigenvalues, eigenvectors = eigsh(matrix, k=26, which="SA", v0=ident, tol=2e-11)
    order = np.argsort(eigenvalues)
    eigenvalues, eigenvectors = eigenvalues[order], eigenvectors[:, order]
    ground = eigenvectors[:, 0]
    residual = np.linalg.norm(matrix @ ground-eigenvalues[0]*ground)
    assert residual < 5e-9
    gaps = eigenvalues-eigenvalues[0]
    calibration = 2*rewire*np.sqrt(family.active*(family.slots-family.active+1))/family.slots
    coo = family.rewire.tocoo()
    results = []
    for index, x in enumerate(family.shape_weights().T):
        marks = x-(x @ ground**2)
        source = marks*ground
        strength = 2*source @ (matrix @ source-eigenvalues[0]*source)
        direct = -rewire*np.sum(coo.data*(x[coo.row]-x[coo.col])**2*ground[coo.row]*ground[coo.col])
        assert abs(strength-direct)<1e-10 and -1e-12<=strength<=calibration+1e-12
        low = (gaps>5e-9)&(gaps<=rewire/2)
        oscillator = 2*gaps*(eigenvectors.T @ source)**2
        detectable = (gaps>5e-9)&(oscillator>1e-7*max(strength, 1e-12))
        results.append({"probe": index, "total_energy_weight": float(strength),
                        "swap_commutator_identity_discrepancy": float(abs(strength-direct)),
                        "low_energy_weight_up_to_half_rewire": float(np.sum(oscillator[low])),
                        "first_detected_gap": float(min(gaps[detectable])) if np.any(detectable) else None,
                        "lowest_detected_EW_fraction": float(oscillator[np.flatnonzero(detectable)[0]]/strength)
                        if np.any(detectable) else None})
    return {"vertices": family.count, "representable_flux": family.cutoff, "matter_hop": hop,
            "electric": electric, "rewire": rewire, "states": size,
            "ground_vector_residual": float(residual),
            "ground_multiplicity_within_resolution": int(np.sum(gaps<5e-9)),
            "first_resolved_energy": float(np.min(gaps[gaps>5e-9])),
            "spectral_window_complete_up_to_half_rewire": bool(gaps[-1]>rewire/2),
            "last_energy_sample": float(gaps[-1]), "uniform_energy_weight_ceiling": calibration,
            "responses": results}


def dynamics(family, hop, electric, rewire):
    matrix = family.matrix(hop, electric, rewire)
    kept, other = family.placed, family.elsewhere
    eta = family.eta(rewire)
    slab = matrix[other, :][:, kept]
    # This exact norm saturates the whole-graph estimate in the empty fiber.
    local_norm = float(svds(slab, k=1, v0=np.ones(min(slab.shape)), return_singular_vectors=False)[0])
    assert abs(local_norm-eta)<2e-14
    block = matrix[kept, :][:, kept]
    bare = family.matrix(hop, electric, 0.)[kept, :][:, kept]
    diagonal = rewire*(1-family.active/family.slots)*(family.active-family.forced[kept])
    assert np.max(abs((block-bare-diags(diagonal)).data), initial=0.)<3e-14
    layer_checks = []
    for d, (before, after) in enumerate(zip(family.layers, family.layers[1:])):
        trans = matrix[after, :][:, before]
        measured = float(svds(trans, k=1, v0=np.ones(min(trans.shape)),
                              return_singular_vectors=False)[0])
        upper = rewire/family.slots*(d+1)*np.sqrt((family.active-d)*(family.slots-family.active-d))
        assert abs(measured-upper)<3e-14
        layer_checks.append({"distance": d, "actual_block_norm": measured, "bound": upper})
    rows = []
    for flux in (0, 1):
        psi = family.initial(flux)
        for time in TIMES:
            live = expm_multiply(-1j*time*matrix, psi)
            retained = expm_multiply(-1j*time*block, psi[kept])
            old = expm_multiply(-1j*time*bare, psi[kept])
            missing = float(np.vdot(live[other], live[other]).real)
            excursion = float(np.sum(family.distance*abs(live)**2))
            error = np.sqrt(np.linalg.norm(live[kept]-retained)**2+missing)
            overlap = abs(np.vdot(old, retained))**2
            envelope = np.sin(min(np.pi/2, eta*time))**2
            radius = np.sinh(eta*time)**2
            assert missing<=envelope+1e-11 and excursion<=radius+1e-11 and error<=eta*time+1e-11
            rows.append({"initial_circulation": flux, "time": time, "left_reference_probability": missing,
                         "leave_probability_envelope": float(envelope), "mean_changed_edges": excursion,
                         "distance_envelope": float(radius), "conditional_generator_norm_error": float(error),
                         "blocked_vs_rewire_disabled_infidelity": float(max(0., 1-overlap))})
    return {"vertices": family.count, "link_count": family.active, "slots": family.slots,
            "eta": eta, "exact_exit_norm": local_norm, "distance_layer_checks": layer_checks,
            "time_readouts": rows}


def dense_chain_distance():
    """Count unlabeled graph mismatch by the excess number of four-cycles."""
    rows = []
    for side in (6, 12, 24, 48, 64, 96):
        count = side**3
        active = 3*count
        slots = comb(count, 2)
        eta = .1*np.sqrt(active*(slots-active))/slots
        radius = 41*count/75
        wedge_exclusive_radius = 43*count/320
        retain_99 = np.arcsin(.1)/eta
        chain_one_percent = np.arcsinh(np.sqrt(.01*radius))/eta
        neutral_leak = 4*active/(slots-active+1)
        rows.append({"cubic_side": side, "vertices": count, "eta": float(eta),
                     "minimum_edges_changed_to_any_block_chain_lower_bound": int(np.ceil(radius)),
                     "minimum_edges_changed_to_wedge_exclusive_chain_lower_bound": int(
                         np.ceil(wedge_exclusive_radius)),
                     "one_percent_exact_graph_escape_time_lower_bound": float(retain_99),
                     "one_percent_chain_probability_time_lower_bound": float(chain_one_percent),
                     "one_percent_wedge_exclusive_chain_probability_time_lower_bound": float(
                         np.arcsinh(np.sqrt(.01*wedge_exclusive_radius))/eta),
                     "empty_swap_all_times_escape_upper_bound": float(neutral_leak),
                     "normalized_shape_energy_weight_ceiling": float(
                         .2/slots*np.sqrt(active*(slots-active+1)))})
    return rows


def johnson_control(family):
    matrix = family.matrix(0., .25, .1)
    a, b, g = family.active, family.slots, .1
    sector = min(a, b-a)
    index = np.arange(sector+1)
    energies = (g/b)*index*(b+1-index)+family.model.COST*family.active
    weights = np.array([(comb(b, k)-(comb(b, k-1) if k else 0))/comb(b, a) for k in index])
    initial = family.initial(0)
    starting_state = int(np.flatnonzero(initial)[0])
    rows = []
    for time in TIMES:
        predicted = abs(weights @ np.exp(-1j*energies*time))**2
        observed = abs(expm_multiply(-1j*time*matrix, initial)[starting_state])**2
        assert abs(predicted-observed)<6e-12
        rows.append({"time": time, "survival": float(observed),
                     "analytic_spectrum_error": float(abs(observed-predicted))})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cp12-model", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    model = load_cp12(args.cp12_model)
    small = Family(model, 4, 4, 2)
    refined = Family(model, 4, 4, 4)
    bigger = Family(model, 5, 4, 1)
    spectra = []
    for family, hop, e in ((small, .35, .25), (refined, .35, .25), (small, 1., .25),
                            (refined, 1., .25), (refined, 1., .02), (bigger, .35, .25)):
        spectra.append(spectral_response(family, hop, e, .1))
    result = {"live_square_with_matter": dynamics(refined, 1., .25, .1),
              "empty_swap_exact_survival": johnson_control(small),
              "coupled_spectral_response": spectra, "cubic_lifetime_bounds": dense_chain_distance()}
    args.output.write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
