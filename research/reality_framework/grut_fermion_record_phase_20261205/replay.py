#!/usr/bin/env python3
"""Replay the held-out record receiver and the matched alternative."""

import argparse
from dataclasses import replace
import hashlib
import json
from math import cos, pi, sqrt
import os
from pathlib import Path
import platform

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import scipy
from scipy.linalg import block_diag
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from exchange import (
    ARMS, DETECTOR, ROUTES, SOURCE, WORK_MODES,
    Fock, Law, branch_maps, clock_only, hamiltonian, inclusion, indices, max_abs,
)


HERE = Path(__file__).resolve().parent
PEAK = pi / 2.
TIMES = np.linspace(0., 2. * PEAK, 41)
WINDOW = (18, 19, 20, 21, 22)
PEAK_INDEX = 20
PARKED = (4, 5)
ACTIVE = (0, 2)
ACTIVE_OTHER = (1, 3)
DIFFERENT_FINAL = (0, 1)


def evolution(h, start, times=TIMES):
    spectrum, basis = np.linalg.eigh(h)
    return (np.exp(-1j * np.outer(times, spectrum)) * (basis.T.conj() @ start)) @ basis.T


def initial(fock, occupied):
    psi = np.zeros(WORK_MODES * fock.size)
    psi[indices(SOURCE, fock.size)] = fock.state(occupied)
    return psi


def scores(fock, matter, wave):
    a = wave[:, indices(ARMS[0][-1], fock.size)]
    b = wave[:, indices(ARMS[1][-1], fock.size)]
    coh = np.sum(a * b.conj(), axis=1)
    x = wave[:, indices(SOURCE, fock.size)] @ fock.state(matter)

    def prob(a):
        return np.sum(abs(a) ** 2, axis=1).tolist()

    return {
        "source": prob(wave[:, indices(SOURCE, fock.size)]),
        "source_return_real": x.real.tolist(), "source_return_imag": x.imag.tolist(),
        "port_a": prob(a), "port_b": prob(b), "coherence_real": coh.real.tolist(), "coherence_imag": coh.imag.tolist(),
        "symmetric_port_effect": prob((a + b) / sqrt(2.)),
        "receiver": prob(wave[:, indices(DETECTOR, fock.size)]),
    }


def run(fock, law, occupied):
    h = hamiltonian(fock, law)
    start = initial(fock, occupied)
    wave = evolution(h, start)
    norm_error = max_abs(np.sum(abs(wave)**2, axis=1) - 1.)
    exact_time = expm_multiply(csr_matrix(-1j * PEAK * h), start, traceA=-1j * PEAK * np.trace(h))
    vector_error = float(np.linalg.norm(wave[PEAK_INDEX] - exact_time))
    assert max(norm_error, vector_error) < 1.e-11
    maps = branch_maps(fock, law)
    a, b = [maps[arm[-1]] @ fock.state(occupied) for arm in ARMS]
    overlap = (a @ b).item()
    data = scores(fock, occupied, wave)
    return {"occupation": list(occupied), "branch_overlap": overlap,
            "return_a": [list(fock.states[i]) for i in np.flatnonzero(a)],
            "return_b": [list(fock.states[i]) for i in np.flatnonzero(b)],
            "max_norm_error": norm_error, "dense_sparse_vector_error": vector_error,
            "scores": data}


def block_invariance(fock, law, occupied, *, detector):
    w = inclusion(fock, law, occupied, detector)
    rates = law.rates()[:(5 if detector else 4)]
    e = law.energies()[:(6 if detector else 5)]
    quotient = np.diag(e) + np.diag(rates, 1) + np.diag(rates, -1)
    h = hamiltonian(fock, law)
    error = max(max_abs(h @ w - w @ quotient), max_abs(w.T @ w - np.eye(len(e))))
    assert error < 5.e-13
    return error


def tree_gauge_audit(fock, law):
    cut = replace(law, receiver=False)
    blocks = block_diag(*branch_maps(fock, cut))
    h = hamiltonian(fock, cut)
    reference = np.kron(clock_only(cut), fock.eye)
    blocks_error = max_abs(blocks.T @ blocks - np.eye(len(h)))
    error = max_abs(blocks.T @ h @ blocks - reference)
    assert max(blocks_error, error) < 5.e-13
    resolvents = []
    source_factor = indices(SOURCE, fock.size)
    for z in (.7 + .2j, -1. + .3j, 2. + 1.1j):
        projected = np.linalg.inv(z * np.eye(len(h)) - h)[source_factor, source_factor]
        scalar = np.linalg.inv(z * np.eye(WORK_MODES) - clock_only(cut))[SOURCE, SOURCE]
        assert max_abs(projected - scalar * fock.eye) < 2.e-13
        resolvents.append({"z": [z.real, z.imag], "reference": [scalar.real, scalar.imag],
                           "error": max_abs(projected - scalar * fock.eye)})
    return {"block_error": error, "resolvents": resolvents}


def exterior_power_audit():
    max_error, hops = 0., 0
    for number in range(7):
        fock = Fock(number)
        for i, j in sorted({tuple(sorted(edge)) for arm in ROUTES for edge in arm}):
            permutation = np.eye(6)
            permutation[[i, j], :] = permutation[[j, i], :]
            lift = np.array([[np.linalg.det(permutation[np.ix_(a, b)]) for b in fock.states] for a in fock.states])
            calculated = fock.swap(i, j)
            max_error = max(max_error, max_abs(lift - calculated))
            hops += 1
    assert max_error == 0.
    return {"fock_sectors": 7, "operator_checks": hops, "max_difference": max_error}


def order_audit(fock):
    # A partial order change gives different signs within the sector.
    alternative = Fock(fock.number, (0, 2, 4, 1, 3, 5))
    signs = [(-1) ** sum(alternative.rank[i] > alternative.rank[j] for n, i in enumerate(x) for j in x[n + 1:])
             for x in fock.states]
    gauge = np.kron(np.eye(WORK_MODES), np.diag(signs))
    results = {}
    for name, law in (("primary", Law()), ("extra_phase", Law(additional_phase=True)),
                      ("live_matter", Law(bare_hop=.005))):
        h = hamiltonian(fock, law)
        changed = hamiltonian(alternative, law)
        error = max_abs(gauge @ h @ gauge - changed)
        assert error == 0.
        results[name] = error
    return results


def pure_hop_audit(fock):
    """Check the active path signs from occupied-to-empty hops alone."""
    signs = {}
    for occupied in (ACTIVE, ACTIVE_OTHER):
        results = []
        for arm in ROUTES:
            vector = fock.state(occupied)
            for i, j in arm:
                moved = (fock.hop(i, j) + fock.hop(j, i)) @ vector
                assert np.linalg.norm(moved) == 1.
                vector = moved
            results.append(float(vector @ fock.state(occupied)))
        assert results == [1., -1.]
        signs[str(occupied)] = results
    return signs


def pair_support_audit(fock):
    out = {}
    for occupied in (ACTIVE, ACTIVE_OTHER, PARKED):
        double_weight = 0.
        matter = fock.state(occupied)
        for route in ROUTES:
            at = matter
            for i, j in route:
                doubled = fock.occupancy(i) @ fock.occupancy(j)
                end = fock.swap(i, j) @ at
                double_weight = max(double_weight, float(at @ doubled @ at), float(end @ doubled @ end))
                at = end
        assert double_weight == 0.
        out[str(occupied)] = double_weight
    return out


def eliminated_phase_audit(fock):
    h = hamiltonian(fock, Law(receiver=False))
    output = {}
    for occupied, expected in ((PARKED, 1.), (ACTIVE, -1.), (ACTIVE_OTHER, -1.)):
        retained = [v * fock.size + fock.index[occupied] for v in (SOURCE, ARMS[0][-1], ARMS[1][-1])]
        omitted = [i for i in range(len(h)) if i not in retained]
        a = h[np.ix_(retained, retained)]
        b = h[np.ix_(omitted, retained)]
        d = h[np.ix_(omitted, omitted)]
        values = []
        for z in (.7 + .2j, -1. + .3j, 2. + 1.1j):
            eff = a + b.T @ np.linalg.solve(z * np.eye(len(d)) - d, b)
            assert abs(eff[1, 0]) > 1.e-5
            ratio = eff[2, 0] / eff[1, 0]
            assert abs(ratio - expected) < 5.e-13
            values.append({"z": [z.real, z.imag], "ratio": [ratio.real, ratio.imag]})
        output[str(occupied)] = values
    return output


def detector_effect_audit(fock):
    maps = branch_maps(fock, Law())
    exchange = maps[ARMS[1][-1]]
    assert max_abs(maps[ARMS[0][-1]] - fock.eye) == 0.
    assert max(max_abs(exchange - exchange.T), max_abs(exchange @ exchange - fock.eye)) == 0.
    expected = (fock.eye + exchange) / 2.
    h = hamiltonian(fock, Law())
    eig, vectors = np.linalg.eigh(h)
    receiver, source = (vectors[indices(j, fock.size)] for j in (DETECTOR, SOURCE))
    error = 0.
    for t in TIMES:
        transfer = (receiver * np.exp(-1j * t * eig)) @ source.T
        got = transfer.conj().T @ transfer
        error = max(error, max_abs(got - np.sin(t) ** 10 * expected))
    assert error < 5.e-12
    return {"max_full_detector_effect_error": error, "even_sector_rank": int(np.trace(expected))}


def case_set(fock):
    cut = Law(receiver=False)
    controls = {
        "parked": (Law(), PARKED),
        "active": (Law(), ACTIVE),
        "active_other": (Law(), ACTIVE_OTHER),
        "parked_cut": (cut, PARKED),
        "active_cut": (cut, ACTIVE),
        "active_other_cut": (cut, ACTIVE_OTHER),
        "which_path_cut": (cut, DIFFERENT_FINAL),
        "unsigned_active": (Law(unsigned=True), ACTIVE),
        "active_no_double": (Law(block_double=True), ACTIVE),
        "parked_no_double": (Law(block_double=True), PARKED),
        "paired_change_active": (Law(paired_change=True), ACTIVE),
        "paired_change_parked": (Law(paired_change=True), PARKED),
        "live_matter_active": (Law(bare_hop=.005), ACTIVE),
        "live_matter_parked": (Law(bare_hop=.005), PARKED),
        "extra_phase_active": (Law(additional_phase=True), ACTIVE),
        "extra_phase_active_other": (Law(additional_phase=True), ACTIVE_OTHER),
        "extra_phase_active_cut": (Law(additional_phase=True, receiver=False), ACTIVE),
    }
    return {name: run(fock, law, occupied) for name, (law, occupied) in controls.items()}


def decision(fock, cases):
    def peak(name, key="receiver"):
        return cases[name]["scores"][key][PEAK_INDEX]

    window = {}
    for name in ("parked", "active", "active_other"):
        data = cases[name]["scores"]["receiver"]
        window[name] = {"minimum": min(data[i] for i in WINDOW), "maximum": max(data[i] for i in WINDOW)}
    lower = cos(pi / 20.) ** 10
    assert window["parked"]["minimum"] >= .85 and abs(window["parked"]["minimum"] - lower) < 5.e-12
    assert max(window[n]["maximum"] for n in ("active", "active_other")) <= 1.e-10
    assert max_abs(np.array(cases["parked"]["scores"]["receiver"]) - np.sin(TIMES) ** 10) < 5.e-12
    assert max(cases["paired_change_active"]["scores"]["receiver"]) < 5.e-12
    matched = ("source", "source_return_real", "source_return_imag", "port_a", "port_b")
    names = ("parked_cut", "active_cut", "active_other_cut", "which_path_cut", "extra_phase_active_cut")
    differences = {
        n: max(max_abs(np.array(cases[n]["scores"][k]) - cases["parked_cut"]["scores"][k]) for k in matched)
        for n in names
    }
    assert max(differences.values()) < 5.e-12
    assert max(max(cases[n]["scores"]["receiver"]) for n in names) < 5.e-12

    fractions = {}
    for name, expected in zip(names, (1., 0., 0., .5, 1.), strict=True):
        weight = peak(name, "port_a") + peak(name, "port_b")
        fractions[name] = peak(name, "symmetric_port_effect") / weight
        assert abs(fractions[name] - expected) < 5.e-12
    for a, b in (("parked", "parked_no_double"), ("active", "active_no_double")):
        assert max(max_abs(np.array(cases[a]["scores"][k]) - cases[b]["scores"][k])
                   for k in cases[a]["scores"]) < 5.e-12

    eps = .02
    matrix_size = float(np.linalg.norm(fock.matter_hopping(.005), ord=2))
    max_dark = (eps * PEAK) ** 2
    assert matrix_size <= eps + 5.e-12
    assert peak("live_matter_active") <= max_dark + 5.e-12
    assert peak("live_matter_parked") >= 1. - max_dark - 5.e-12
    assert abs(peak("unsigned_active") - 1.) < 5.e-12
    assert abs(peak("extra_phase_active") - 1.) < 5.e-12
    assert peak("extra_phase_active_other") < 5.e-12
    invariance = {
        "bright": block_invariance(fock, Law(), PARKED, detector=True),
        "dark": block_invariance(fock, Law(), ACTIVE, detector=False),
        "other_dark": block_invariance(fock, Law(), ACTIVE_OTHER, detector=False),
        "paired_change": block_invariance(fock, Law(paired_change=True), ACTIVE, detector=False),
        "additional_phase": block_invariance(fock, Law(additional_phase=True), ACTIVE, detector=True),
        "no_double": block_invariance(fock, Law(block_double=True), ACTIVE, detector=False),
    }
    extra_null = {}
    for number in (0, 1):
        f = Fock(number)
        extra_null[str(number)] = max_abs(hamiltonian(f, Law()) - hamiltonian(f, Law(additional_phase=True)))
        assert extra_null[str(number)] == 0.
    extra_magnitudes = max_abs(abs(hamiltonian(fock, Law())) - abs(hamiltonian(fock, Law(additional_phase=True))))
    assert extra_magnitudes == 0.
    return {
        "window": window, "mathematical_continuous_bright_lower": lower,
        "detector_at_peak": {name: peak(name) for name in cases},
        "passive_symmetric_port_fraction": fractions, "passive_source_and_population_mismatch": differences,
        "matter_perturbation": {"norm": matrix_size, "declared_norm_bound": eps, "dark_upper_at_peak": max_dark},
        "invariant_spaces": invariance, "extra_phase_mismatch_zero_and_one_matter": extra_null,
        "passive_reference_tree": tree_gauge_audit(fock, Law()),
        "passive_extra_phase_tree": tree_gauge_audit(fock, Law(additional_phase=True)),
        "fock_basis_order_error": order_audit(fock), "exterior_power_audit": exterior_power_audit(),
        "signs_from_only_occupied_to_empty_hops": pure_hop_audit(fock),
        "highest_double_weight_on_either_side_of_each_step": pair_support_audit(fock),
        "extra_phase_two_particle_matrix_element_magnitude_mismatch": extra_magnitudes,
        "effective_exchange_to_reference_ratio": eliminated_phase_audit(fock),
        "full_matter_receiver_effect": detector_effect_audit(fock),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default=HERE / "data", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    fock = Fock()
    cases = case_set(fock)
    outcome = decision(fock, cases)
    common = {
        "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
        "spec_sha256": hashlib.sha256((HERE / "TEST_SPEC.md").read_bytes()).hexdigest(),
        "time_samples": TIMES.tolist(), "registered_indices": WINDOW, "work_modes": WORK_MODES,
        "orbitals": len(fock.order), "fermions": fock.number, "hilbert_dimension_one_work_excitation": WORK_MODES * fock.size,
    }
    for name, result in (("trajectories", cases), ("results", outcome)):
        (args.output / (name + ".json")).write_text(json.dumps(common | {name: result}, indent=2, sort_keys=True,
                                                               allow_nan=False) + "\n")
    print(json.dumps({"window": outcome["window"], "passive": outcome["passive_symmetric_port_fraction"],
                      "live": outcome["matter_perturbation"], "detectors_at_peak": outcome["detector_at_peak"]},
                     indent=2))


if __name__ == "__main__":
    main()
