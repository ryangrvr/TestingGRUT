#!/usr/bin/env python3
"""Reproduce hub, mobile-collision and matched-response comparisons."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
from math import acosh, cos, pi, sqrt, tanh

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import scipy
from scipy import sparse

from encounters import (
    DELTA, G, GAMMA, PEER_HOP, WORK_HOP, LineEncounters, evolve, evolve_mesh,
    labelled_ring, max_entry, relative_ring, time_prescription,
)


SOURCE = Path(__file__).resolve().parent
HUB_SIZES = (2, 8, 32, 128, 512, 2048, 8192, 32768)
PAIR_SIZES = (16, 32, 64, 128, 256, 512)
LINE_SIZES = ((6, 2), (8, 3), (10, 4), (12, 5))
STARTS = ("uniform", "separated")


def diagonal_evolution(h, initial, time):
    eig, basis = np.linalg.eigh(h)
    phases = np.exp(-1j * time * eig)
    if initial.ndim == 2:
        phases = phases[:, None]
    return basis @ (phases * (basis.T.conj() @ initial))


def hub_case(n, compensated):
    time = time_prescription(n)
    diag = GAMMA if compensated else 0.
    near = G / sqrt(n)
    other = G * sqrt(1. - 1. / n)
    marked = np.array([[diag, near, other], [near, 0., 0.], [other, 0., DELTA]])
    unmarked = np.array([[diag, G], [G, DELTA]])
    output = np.abs(diagonal_evolution(marked, np.array([1., 0., 0.]), time)) ** 2
    false = float(abs(diagonal_evolution(unmarked, np.array([1., 0.]), time)[1]) ** 2)
    return {"correct_dock": float(output[1]), "other_docks": float(output[2]),
            "reference_all_docks": false, "reference_one_dock": false / n}


def hub_audit():
    n = 8
    result = {}
    for compensated in (False, True):
        exact = np.diag([GAMMA if compensated else 0., 0.] + [DELTA] * (n - 1))
        exact[0, 1:] = exact[1:, 0] = G / sqrt(n)
        initial = np.zeros(n + 1)
        initial[0] = 1.
        out = diagonal_evolution(exact, initial, time_prescription(n))
        err = abs(abs(out[1]) ** 2 - hub_case(n, compensated)["correct_dock"])
        assert err < 1.e-13
        result[str(compensated)] = float(err)
    return result


def pair_case(length):
    time = time_prescription(length)
    x = np.zeros((length + 1, 2))
    x[:length, 0] = 1. / sqrt(length)
    x[length // 2, 1] = 1.
    results = {}
    for name, comp, mark in (("compensated_marked", True, True), ("uncompensated_marked", False, True),
                              ("compensated_unmarked", True, False)):
        h = relative_ring(length, compensated=comp, marked=mark)
        eig, u = np.linalg.eigh(h.toarray())
        wave = u @ (np.exp(-1j * time * eig)[:, None] * (u.T @ x))
        p = {s: float(abs(wave[-1, i]) ** 2) for i, s in enumerate(STARTS)}
        results[name] = {"dock_probability": p}
        if comp and not mark:
            z = np.array([1.] * length + [-G / DELTA])
            error = np.linalg.norm(h @ z) / np.linalg.norm(z)
            assert error < 1.e-12
            results[name]["dressed_zero_mode_error"] = float(error)
        if not (comp and mark):
            continue
        assert eig[0] < 0. < eig[1]
        weight = float(abs(u[-1, 0]) ** 2)
        e = float(eig[0])
        coefficient = 2. * weight * (G / abs(e) - GAMMA / G)
        envelope = coefficient ** 2 / length
        # The spectral decomposition of the exact time amplitude gives the
        # same total variation over its sole negative and positive coefficients.
        spectral_weights = u[-1, :] * (u.T @ x[:, 0])
        spectral_envelope = float(np.sum(np.abs(spectral_weights)) ** 2)
        a = 2. * (WORK_HOP + PEER_HOP) + GAMMA
        mu = 2. * G ** 2 / (sqrt(a ** 2 + 4. * G ** 2) + a)
        simple_bound = min(1., (2. * G / mu) ** 2 / length)
        assert abs(envelope - spectral_envelope) < 5.e-12
        assert p["uniform"] <= envelope + 5.e-12 <= simple_bound + 1.e-11
        results[name] |= {"bound_state_energy": e, "bound_state_dock_weight": weight,
                          "spectral_all_time_upper_uniform": envelope,
                          "certified_simple_all_time_upper_uniform": simple_bound,
                          "scaled_spectral_upper": length * envelope}
    return {"length": length, "time": time, "arms": results}


def ring_audit():
    result = {}
    for mark in (False, True):
        full, isometry = labelled_ring(7, compensated=True, marked=mark)
        reduced = relative_ring(7, compensated=True, marked=mark)
        error = max_entry(full @ isometry - isometry @ reduced)
        ortho = max_entry(isometry.T @ isometry - sparse.eye(reduced.shape[0], format="csr"))
        assert max(error, ortho) < 1.e-13
        initial = np.zeros(reduced.shape[0])
        initial[3] = 1.
        a = evolve(full, isometry @ initial, 3.7)
        b = isometry @ evolve(reduced, initial, 3.7)
        vector = float(np.linalg.norm(b - a))
        assert vector < 1.e-12
        result[str(mark)] = {"intertwining_error": error, "isometry_error": ortho, "vector_error": vector}
    return result


def phase_integral(time):
    half_angle = DELTA * time / 2.
    periods = int(half_angle // pi)
    return 4. * (2. * periods + 1. - cos(half_angle - periods * pi)) / DELTA


def line_case(n, m, *, compensated, mobile):
    system = LineEncounters(n, m, mobile)
    start = system.starts()
    reference = system.hamiltonian(compensated=compensated)
    records = {}
    for sample, time in (("hub_time", time_prescription(m)), ("linear_time", n / (WORK_HOP + PEER_HOP))):
        mesh = evolve_mesh(reference, start, time)
        ref = mesh[-1]
        max_error = float(np.max(np.abs(np.sum(np.abs(ref) ** 2, axis=0) - 1.)))
        outcome, all_docks, vector_sq, access, access_sqrt, q_ref = [], [], [], [], [], []
        grid = np.linspace(0., time, len(mesh))
        phase = abs(np.exp(-1j * DELTA * grid) - 1.)
        for j, support in enumerate(system.access):
            targets = system.docks[j]
            norms = np.sum(abs(mesh[:, support]) ** 2, axis=1)
            access.append(np.trapezoid(norms, grid, axis=0))
            access_sqrt.append(G * np.trapezoid(phase[:, None] * np.sqrt(norms), grid, axis=0))
            q_ref.append(np.sum(abs(ref[targets]) ** 2, axis=0))
            marked = system.hamiltonian(compensated=compensated, mark=j)
            wave = evolve(marked, start, time)
            max_error = max(max_error, float(np.max(np.abs(np.sum(abs(wave) ** 2, axis=0) - 1.))))
            outcome.append(np.sum(abs(wave[targets]) ** 2, axis=0))
            all_docks.append(np.sum(abs(wave[system.free_size:]) ** 2, axis=0))
            # Phase rotation removes the arbitrary marker detuning from the
            # comparison Hamiltonian. It preserves the dock readout.
            wave[targets] *= np.exp(-1j * DELTA * time)
            vector_sq.append(np.sum(abs(wave - ref) ** 2, axis=0))
        assert max_error < 5.e-10
        bright = G * phase_integral(time)
        assert np.max(np.sum(vector_sq, axis=0)) <= bright ** 2 + 5.e-10
        result = {}
        for i, prep in enumerate(STARTS):
            p = np.asarray(outcome)[:, i]
            false = np.asarray(q_ref)[:, i]
            bound = min(1., (sqrt(false.sum()) + bright) ** 2 / m)
            assert p.mean() <= bound + 5.e-10
            result[prep] = {"correct_each": p.tolist(), "correct_mean": float(p.mean()),
                            "total_dock_weight_each": np.asarray(all_docks)[:, i].tolist(),
                            "reference_each_dock": false.tolist(), "reference_total_docks": float(false.sum()),
                            "integrated_reference_access_each": np.asarray(access)[:, i].tolist(),
                            "phase_weighted_reference_integrals": np.asarray(access_sqrt)[:, i].tolist(),
                            "gauge_distance_squared_sum": float(np.sum(vector_sq, axis=0)[i]),
                            "proven_mean_upper": float(bound), "registered_pass": bool(p.mean() >= .80)}
        records[sample] = {"time": time, "preparations": result, "phase_integral": bright,
                           "max_norm_error": max_error}
    print("line", n, m, "compensated", compensated, "mobile", mobile, flush=True)
    return {"length": n, "peers": m, "compensated": compensated, "mobile": mobile,
            "dimension": system.size, "free_dimension": system.free_size,
            "dressed_zero_mode_error": system.null_error() if compensated else None, "samples": records}


def line_audit():
    app = LineEncounters(6, 2)
    h = app.hamiltonian(compensated=True, mark=1)
    initial = app.starts()
    sample = time_prescription(2)
    direct = evolve(h, initial, sample)
    dense = diagonal_evolution(h.toarray(), initial, sample)
    reference = app.hamiltonian(compensated=True)
    expected = np.zeros(app.size)
    expected[app.docks[1]] = -DELTA
    mark_error = max_entry(h - reference - sparse.diags(expected, format="csr"))
    expected.fill(0.)
    for modes in app.access:
        expected[modes] = G ** 2
    access_error = max_entry(app.tunnel @ app.tunnel - sparse.diags(expected, format="csr"))
    mesh = evolve_mesh(reference, initial, sample)
    comparison = evolve(reference, initial, sample)
    errs = [float(np.linalg.norm(direct - dense)), float(np.linalg.norm(mesh[-1] - comparison))]
    assert max(*errs, mark_error, access_error) < 5.e-10
    return {"sparse_dense_vector_difference": errs[0], "mesh_absolute_difference": errs[1],
            "dressed_zero_mode_error": app.null_error(), "marker_support_error": mark_error,
            "mutually_exclusive_weighted_access_error": access_error}


def projected_response(a, coupling, d, u, omega):
    retained = np.eye(len(a))
    identity = np.eye(len(d))
    c = coupling.T @ np.linalg.solve(d, coupling)
    x = np.linalg.solve(d, coupling)
    slope = x.T @ x
    quadratic = x.T @ np.linalg.solve(d, x)

    def inverse_projected_response(z):
        return z * retained - a - coupling.T @ np.linalg.solve(z * identity - d, coupling)

    zero, plus, minus = (inverse_projected_response(z) for z in (0., omega, -omega))
    error = 0.
    full = np.block([[a, coupling.T], [coupling, d]])
    for z, target in ((omega, plus), (-omega, minus)):
        inverse = np.linalg.inv(z * np.eye(len(full)) - full)
        got = np.linalg.inv(inverse[:len(a), :len(a)])
        error = max(error, float(np.max(abs(got - target))))
    assert error < 1.e-12
    even = (plus + minus - 2. * zero) / (2. * omega ** 2)
    get = lambda matrix: float(u @ matrix @ u)
    c_u, z_u, w_u = (get(mat) for mat in (c, slope, quadratic))
    lower = z_u ** 2 / c_u
    assert get(even) + 1.e-14 >= w_u >= lower - 1.e-14
    direct_even = ((zero + omega * (retained + slope)) + (zero - omega * (retained + slope)) - 2. * zero) / (2. * omega ** 2)
    assert abs(get(direct_even)) < 1.e-14
    return {"probe_energy": omega, "static_shift_magnitude": c_u, "virtual_norm_loading": z_u,
            "quadratic_response": w_u, "moment_lower_bound": lower, "held_out_even_response": get(even),
            "intercept_slope_matched_direct_even_response": get(direct_even),
            "projected_full_resolvent_error": error,
            "inverse_response": {"minus": get(minus), "zero": get(zero), "plus": get(plus)}}


def spectroscopy():
    single = projected_response(np.array([[GAMMA]]), np.array([[G]]), np.array([[DELTA]]), np.array([1.]), DELTA / 2.)
    d = np.diag([3., 9., 12.])
    b = np.array([[.37, .08], [.24, -.22], [.31, .47]])
    a = np.array([[1.2, -.10], [-.10, .73]]) + b.T @ np.linalg.solve(d, b)
    multiple = projected_response(a, b, d, np.array([1., -1.]) / sqrt(2.), 1.5)
    # The accessible internal mode is physically fixed while the coupling
    # rotates into another, equal-energy mode that the receiver cannot read.
    wave, self_energy = [], []
    reference = np.array([1., 0., 0.])
    time = pi / (DELTA + GAMMA)
    for internal_mode in (1, 2):
        full = np.diag([GAMMA, DELTA, DELTA])
        full[0, internal_mode] = full[internal_mode, 0] = G
        wave.append(diagonal_evolution(full, reference, time))
        self_energy.append([float(full[0, 1:] @ np.linalg.solve(z * np.eye(2) - full[1:, 1:],
                                                               full[1:, 0])) for z in (-5., 0., 5.)])
    p = [float(abs(x[1]) ** 2) for x in wave]
    exact = 4. * G ** 2 / (DELTA + GAMMA) ** 2
    assert max(abs(p[0] - exact), abs(p[1]), abs(wave[0][0] - wave[1][0])) < 5.e-13
    assert self_energy[0] == self_energy[1]
    accessibility = {"time": time, "fixed_dock_number_contrast": p,
                     "retained_projection_difference": float(abs(wave[0][0] - wave[1][0])),
                     "self_energy_at_minus5_zero_plus5": self_energy[0]}
    return {"single_pole": single, "multi_mode_positive_block": multiple,
            "fixed_receiver_across_equivalent_projections": accessibility}


def detuning_audit():
    j = WORK_HOP + PEER_HOP
    local_diagonal = 2. * j + GAMMA
    mu = 2. * G ** 2 / (sqrt(local_diagonal ** 2 + 4. * G ** 2) + local_diagonal)
    half = G / 2.
    if half * (GAMMA + sqrt(half * (half + 4. * j))) <= G ** 2:
        mu = max(mu, half)
    below = (2. * G / mu) ** 2
    middle = 4. * max((2. * (GAMMA + G) / G) ** 2, (G + 4. * j) / (2. * G))
    above = (2. * G / DELTA) ** 2
    tests = []
    for length in (16, 64, 512):
        h = relative_ring(length, compensated=True, marked=True).toarray()
        shift = np.zeros(length + 1)
        shift[:length] = 1. / sqrt(length)
        free_eigenvalues = 2. * j * (1. - np.cos(2. * pi * np.arange(length) / length))
        errors = []
        for x in (1.e-5, .01, 1., 4.):
            k = sqrt(x * (x + 4. * j)) * tanh(length * acosh(1. + x / (2. * j)) / 2.)
            errors.append(abs(k * np.mean(1. / (x + free_eigenvalues)) - 1.))
        assert max(errors) < 5.e-10
        rows = {}
        for detuning in (-2., 0., 1., 5., 9.9, 9.999, 10., 12.):
            h[-1, -1] = detuning
            _, u = np.linalg.eigh(h)
            spectral_sum = float(np.sum(np.abs(u[-1] * (u.T @ shift))) ** 2)
            constant = below if detuning <= 0. else above if detuning >= DELTA else middle
            assert spectral_sum <= constant / length + 5.e-10
            rows[str(detuning)] = spectral_sum
        tests.append({"length": length, "spectral_envelopes": rows,
                      "diagonal_resolvent_max_relative_error": float(max(errors))})
    return {"auxiliary_spec_sha256": hashlib.sha256((SOURCE / "DETUNING_AUDIT.md").read_bytes()).hexdigest(),
            "uniform_upper_constant_below_zero": below, "uniform_upper_constant_zero_to_gap": middle,
            "uniform_upper_constant_at_and_above_gap": above, "checks": tests}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", choices=("all", "hub", "ring", "line", "response", "detuning"), default="all", nargs="?")
    parser.add_argument("--output", type=Path, default=SOURCE / "data")
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)

    def save(name, result):
        common = {"spec_sha256": hashlib.sha256((SOURCE / "TEST_SPEC.md").read_bytes()).hexdigest(),
                  "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}
        (args.output / (name + ".json")).write_text(json.dumps(common | result, indent=2, sort_keys=True,
                                                               allow_nan=False) + "\n")

    if args.comparison in ("all", "hub"):
        save("hub", {"audit": hub_audit(),
                     "sizes": {str(n): {"time": time_prescription(n), "compensated": hub_case(n, True),
                                        "uncompensated": hub_case(n, False)} for n in HUB_SIZES}})
    if args.comparison in ("all", "ring"):
        save("relative_ring", {"audit": ring_audit(), "sizes": [pair_case(n) for n in PAIR_SIZES]})
    if args.comparison in ("all", "line"):
        records = [line_case(n, m, compensated=c, mobile=True) for n, m in LINE_SIZES for c in (True, False)]
        records += [line_case(n, m, compensated=True, mobile=False) for n, m in (LINE_SIZES[1], LINE_SIZES[3])]
        save("mobile_line", {"audit": line_audit(), "records": records})
    if args.comparison in ("all", "response"):
        save("response", spectroscopy())
    if args.comparison in ("all", "detuning"):
        save("detuning", detuning_audit())


if __name__ == "__main__":
    main()
