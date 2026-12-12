"""Reproduce the closed microscopic dilution comparisons."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.sparse import diags, identity, kron
from scipy.sparse.linalg import expm_multiply
from scipy.special import gammaln


ROOT = Path(__file__).resolve().parent
W = .125
REFERENCE_DENSITY = .25
ROTOR_MASS = 16.
OMEGA = 2.
VOLUME_MASS = 32.
VOLUME_FREQUENCY = .8
VOLUME_CENTER = -np.log(8.) / 2
END_TIME = np.pi / VOLUME_FREQUENCY
TIMES = np.linspace(0., END_TIME, 401)
COUPLINGS = (0., -W / 2)
KICK_SPEED = .08
MAGNETIC_STRENGTH = ROTOR_MASS * OMEGA**2
REFERENCE_SCALE = np.sqrt(2 * .0625 * (1 + W) * REFERENCE_DENSITY**W / MAGNETIC_STRENGTH)


def import_source(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def classical_cell():
    initial_angle = .12
    initial = [0., initial_angle, 0., 0.]
    controls, records = [], []
    for alpha in COUPLINGS:
        def rhs(_, state):
            rho, angle, volume_p, loop_p = state
            volume_rate = (volume_p - alpha * np.sin(angle) * loop_p) / VOLUME_MASS
            angle_rate = loop_p / ROTOR_MASS - alpha * np.sin(angle) * volume_rate
            volume_force = -VOLUME_MASS * VOLUME_FREQUENCY**2 * (rho - VOLUME_CENTER)
            loop_force = alpha * np.cos(angle) * loop_p * volume_rate - MAGNETIC_STRENGTH * np.sin(angle)
            return np.array([volume_rate, angle_rate, volume_force, loop_force])

        trajectories = [
            solve_ivp(rhs, (0., END_TIME), initial, t_eval=TIMES, method=method,
                      rtol=1e-12, atol=1e-13)
            for method in ("DOP853", "Radau")
        ]
        assert all(s.success for s in trajectories)
        rho, angle, volume_p, loop_p = trajectories[0].y
        difference = np.max(abs(trajectories[0].y - trajectories[1].y))
        corrected_p = volume_p - alpha * np.sin(angle) * loop_p
        energy = (corrected_p**2 / (2 * VOLUME_MASS)
                  + VOLUME_MASS * VOLUME_FREQUENCY**2 * (rho - VOLUME_CENTER)**2 / 2
                  + loop_p**2 / (2 * ROTOR_MASS)
                  + MAGNETIC_STRENGTH * (1 - np.cos(angle)))
        relative_energy_error = np.max(abs(energy / energy[0] - 1))
        assert relative_energy_error < 1e-9 and difference < 1e-8
        record = np.sin(angle) / (REFERENCE_SCALE * np.exp(W * rho / 2))
        records.append(record)

        def kicked_stress_rate(direction):
            increase = direction * VOLUME_MASS * KICK_SPEED
            rho_rate, angle_rate, _, _ = rhs(0, [0, initial_angle, increase, 0])
            return np.cos(initial_angle) * angle_rate / REFERENCE_SCALE - record[0] * W * rho_rate / 2

        kick_coefficient = -(kicked_stress_rate(1) - kicked_stress_rate(-1)) / (2 * KICK_SPEED * record[0])
        predicted = W / 2 + alpha * np.cos(initial_angle)
        assert abs(kick_coefficient - predicted) < 1e-14
        controls.append({
            "alpha": alpha, "eta": -(W / 2 + alpha), "energy": float(energy[0]),
            "maximum_relative_energy_error": float(relative_energy_error),
            "maximum_intersolver_error": float(difference),
            "terminal_b_over_initial": float(np.exp(rho[-1])),
            "terminal_stress_over_initial": float(record[-1] / record[0]),
            "measured_odd_kick_coefficient": float(kick_coefficient),
            "predicted_odd_kick_coefficient": float(predicted),
        })
    differences = abs(records[1] - records[0]) / abs(records[0][0])
    index = int(np.argmax(differences))
    assert differences[index] > 1e-3
    assert abs(controls[0]["energy"] - controls[1]["energy"]) < 1e-14
    return {
        "readout_time": END_TIME, "arms": controls,
        "peak_difference_over_initial": float(differences[index]),
        "peak_difference_time": float(TIMES[index]),
        "terminal_difference_over_initial": float(differences[-1]),
    }


def quantum_cell(volume_dimension, cutoff):
    iv = identity(volume_dimension, format="csr")
    raising = diags(np.sqrt(np.arange(1, volume_dimension)), -1, format="csr")
    density_op = VOLUME_CENTER * iv + (raising + raising.T) / np.sqrt(2 * VOLUME_MASS * VOLUME_FREQUENCY)
    volume_p = 1j * np.sqrt(VOLUME_MASS * VOLUME_FREQUENCY / 2) * (raising - raising.T)
    hv = diags(VOLUME_FREQUENCY * (np.arange(volume_dimension) + .5), format="csr")
    rho, basis_rho = eigh(density_op.toarray())
    stress_units = (basis_rho * np.exp(-W * rho / 2)) @ basis_rho.T / REFERENCE_SCALE
    density_readout = (basis_rho * np.exp(rho)) @ basis_rho.T

    rotor_dimension = 2 * cutoff + 1
    ir = identity(rotor_dimension, format="csr")
    flux = diags(np.arange(-cutoff, cutoff + 1, dtype=float), format="csr")
    shift = diags(np.ones(rotor_dimension - 1), -1, format="csr")
    cosine = (shift + shift.T) / 2
    sine = (shift - shift.T) / (2j)
    dilation = (sine @ flux + flux @ sine) / 2
    hr = flux @ flux / (2 * ROTOR_MASS) + MAGNETIC_STRENGTH * (ir - cosine)
    levels, vectors = eigh(hr.toarray())
    ground, first = vectors[:, 0], vectors[:, 1]
    transition = np.vdot(ground, sine @ first)
    loop_state = np.sqrt(.95) * ground + np.sqrt(.05) * np.exp(-1j * np.angle(transition)) * first

    displacement = -VOLUME_CENTER * np.sqrt(VOLUME_MASS * VOLUME_FREQUENCY / 2)
    number = np.arange(volume_dimension)
    volume_state = np.exp(-displacement**2 / 2 + number * np.log(displacement) - gammaln(number + 1) / 2)
    volume_state /= np.linalg.norm(volume_state)
    initial = np.kron(volume_state, loop_state)
    stress_volume_factor = np.vdot(volume_state, stress_units @ volume_state).real
    stress0 = stress_volume_factor * np.vdot(loop_state, sine @ loop_state).real
    cos_weighted_stress = (stress_volume_factor
                           * np.vdot(loop_state, (sine @ cosine + cosine @ sine) @ loop_state / 2).real)

    def stress_image(state):
        shape = state.reshape(volume_dimension, rotor_dimension)
        return (stress_units @ (sine @ shape.T).T).ravel()

    h0 = kron(hv, ir) + kron(iv, hr)
    cross = kron(volume_p, dilation) / VOLUME_MASS
    positive = kron(iv, dilation @ dilation) / (2 * VOLUME_MASS)
    diagnostics, curves = [], []
    for alpha in COUPLINGS:
        h = (h0 - alpha * cross + alpha**2 * positive).tocsr()
        states = expm_multiply(-1j * h, initial, start=0, stop=END_TIME,
                               num=len(TIMES), traceA=-1j * h.diagonal().sum())
        energy = np.einsum("ti,ti->t", states.conj(), (h @ states.T).T).real
        norms = np.sum(abs(states)**2, axis=1)
        curve = np.array([np.vdot(state, stress_image(state)).real for state in states]) / stress0
        curves.append(curve)

        def density(state):
            shape = state.reshape(volume_dimension, rotor_dimension)
            return np.vdot(shape, density_readout @ shape).real

        def kicked_derivative(direction):
            shift = np.exp(1j * direction * VOLUME_MASS * KICK_SPEED * rho)
            shifted_volume = basis_rho @ (shift * (basis_rho.T @ volume_state))
            kicked = np.kron(shifted_volume, loop_state)
            return 2 * np.vdot(stress_image(kicked), -1j * (h @ kicked)).real

        kick = -(kicked_derivative(1) - kicked_derivative(-1)) / (2 * KICK_SPEED * stress0)
        predicted = W / 2 + alpha * cos_weighted_stress / stress0
        norm_error = np.max(abs(norms - 1))
        energy_error = np.max(abs(energy / energy[0] - 1))
        assert norm_error < 1e-10 and energy_error < 1e-10
        assert abs(kick - predicted) < 1e-5
        diagnostics.append({
            "alpha": alpha, "energy": float(energy[0]),
            "maximum_norm_error": float(norm_error),
            "maximum_relative_energy_error": float(energy_error),
            "initial_density_ratio": float(density(states[0])),
            "terminal_density_ratio": float(density(states[-1])),
            "terminal_stress_over_initial": float(curve[-1]),
            "measured_odd_kick_coefficient": float(kick),
            "predicted_odd_kick_coefficient": float(predicted),
        })
    return {
        "volume_dimension": volume_dimension, "electric_cutoff": cutoff,
        "clamped_quantum_gap": float(levels[1] - levels[0]),
        "clamped_first_transition_stress_matrix_element": float(abs(transition)),
        "initial_stress": float(stress0),
        "initial_energy_difference": diagnostics[1]["energy"] - diagnostics[0]["energy"],
        "peak_stress_difference_over_initial": float(np.max(abs(curves[1] - curves[0]))),
        "terminal_difference_over_initial": float(abs(curves[1][-1] - curves[0][-1])),
        "arms": diagnostics,
    }, np.stack(curves)


def cosmic_response(model):
    par = model.DEFAULT
    k_comoving, gamma0 = 3.5, 1e-4
    start, stop, release = np.log(.8), np.log(1.8), np.log(1.55)
    times = np.linspace(start, stop, 5001)
    held_out = np.linspace(release, stop, 3001)

    def background(log_a, order, order_rate):
        b = np.exp(-3 * log_a)
        rho = model.isotropic_energy(b, order) + par.order_inertia * order_rate**2 / 2
        H = np.sqrt(rho / (3 * par.planck_mass**2))
        enthalpy = b * model.isotropic_energy_density_derivative(b, order) + par.order_inertia * order_rate**2
        return b, H, -enthalpy / (2 * par.planck_mass**2)

    def bg_rhs(log_a, state):
        order, rate = state
        b, H, _ = background(log_a, order, rate)
        acceleration = -3 * H * rate - model.isotropic_energy_order_derivative(b, order) / par.order_inertia
        return np.array([rate, acceleration]) / H

    history = solve_ivp(bg_rhs, (start, stop), [.003, 0.], method="DOP853",
                        rtol=2e-13, atol=2e-14, dense_output=True)
    assert history.success

    def local(log_a):
        b, H, rate = background(log_a, *history.sol(log_a))
        r, static, coupling, _ = model.constitutive_coefficients(b, history.sol(log_a)[0])
        return H, rate, k_comoving**2 * np.exp(-2 * log_a), r, static, coupling

    def kinetic_shift(eta, H, rate):
        return 3 * eta * rate - 9 * (W * eta + eta**2) * H**2

    def tensor(eta):
        def eom(log_a, state):
            gamma, rate, record, record_rate, benchmark, benchmark_rate = state
            H, Hdot, k2, r, static, coupling = local(log_a)
            infinite = static + coupling * r**2
            gap = OMEGA**2 + par.record_speed_squared * k2
            finite_k = infinite - (infinite - static) * OMEGA**2 / gap
            gamma_accel = (-3 * H * rate - (k2 + 2 * infinite / par.planck_mass**2) * gamma
                           - 4 * coupling * r * record / par.planck_mass**2)
            record_accel = (3 * W * H * record_rate - (gap + kinetic_shift(eta, H, Hdot)) * record
                            - OMEGA**2 * r * gamma / 2)
            benchmark_accel = -3 * H * benchmark_rate - (k2 + 2 * finite_k / par.planck_mass**2) * benchmark
            return np.array([rate, gamma_accel, record_rate, record_accel,
                             benchmark_rate, benchmark_accel]) / H

        solution = solve_ivp(eom, (start, stop), [gamma0, 0, 0, 0, gamma0, 0],
                             t_eval=times, method="DOP853", rtol=2e-13, atol=2e-16)
        assert solution.success
        return solution.y

    def stress(eta):
        def eom(log_a, state):
            record, rate = state
            H, Hdot, _, _, _, _ = local(log_a)
            acceleration = 3 * W * H * rate - (OMEGA**2 + kinetic_shift(eta, H, Hdot)) * record
            return np.array([rate, acceleration]) / H

        solution = solve_ivp(eom, (release, stop), [1., 0.], t_eval=held_out,
                             method="DOP853", rtol=2e-13, atol=2e-14)
        assert solution.success
        return solution.y[0]

    def raw_release():
        H0, _, _, _, _, _ = local(release)
        raw0 = np.exp(-3 * W * release / 2)

        def eom(log_a, state):
            H, _, _, _, _, _ = local(log_a)
            position, rate = state
            return np.array([rate, -OMEGA**2 * position]) / H

        solution = solve_ivp(eom, (release, stop), [raw0, -3 * W * H0 * raw0 / 2],
                             t_eval=held_out, method="DOP853", rtol=2e-13, atol=2e-14)
        assert solution.success
        return solution.y[0] / np.exp(-3 * W * held_out / 2)

    base = tensor(0)
    base_release = stress(0)
    baseline = float(np.max(abs(base[0] - base[4])) / gamma0)
    assert abs(baseline / 2.0811857e-4 - 1) < 1e-4
    raw_error = np.max(abs(raw_release() - stress(-W / 2)))
    assert raw_error < 2e-11
    variants = []
    for eta in (-.5, -W / 2, 0., .5):
        gamma = tensor(eta)[0]
        signal = stress(eta)
        variants.append({
            "eta": eta,
            "peak_tensor_change_over_initial": float(np.max(abs(gamma - base[0])) / gamma0),
            "peak_released_record_change": float(np.max(abs(signal - base_release))),
            "terminal_released_record": float(signal[-1]),
        })
    return {"baseline_finite_wave_number_control_difference": baseline,
            "raw_rotor_vs_normalized_release_error": float(raw_error), "variants": variants}


def gauge_bound(seam, n):
    mesh = seam.grow(n)
    outgoing = mesh.outgoing
    edge_number = np.full((n, 3), -1, dtype=np.int64)
    tail, axis = np.where(outgoing >= 0)
    edge_number[tail, axis] = np.arange(len(tail))
    head = outgoing[tail, axis]

    def squares(i, j):
        base = np.flatnonzero((outgoing[:, i] >= 0) & (outgoing[:, j] >= 0))
        side_i, side_j = outgoing[base, i], outgoing[base, j]
        final_i, final_j = outgoing[side_i, j], outgoing[side_j, i]
        if np.any(final_i != final_j):
            raise ValueError("Two paths disagree on the square's final record")
        present = final_i >= 0
        base, side_i, side_j = base[present], side_i[present], side_j[present]
        return base, edge_number[base, i], edge_number[side_i, j], edge_number[side_j, i], edge_number[base, j]

    base, p1, p2, m1, m2 = squares(0, 1)
    centers = mesh.x[base] + mesh.h * np.array([.5, .5, 0.])
    face_packet = seam.bump(np.sum(centers**2, axis=1) / .44**2)
    edge_field = np.zeros(len(tail))
    for edges, orientation in ((p1, 1), (p2, 1), (m1, -1), (m2, -1)):
        np.add.at(edge_field, edges, orientation * face_packet)
    divergence = np.bincount(tail, weights=edge_field, minlength=n) - np.bincount(
        head, weights=edge_field, minlength=n
    )
    curl_norm_squared = 0.
    square_count = 0
    for i, j in ((0, 1), (0, 2), (1, 2)):
        base, p1, p2, m1, m2 = squares(i, j)
        curl = edge_field[p1] + edge_field[p2] - edge_field[m1] - edge_field[m2]
        curl_norm_squared += curl @ curl
        square_count += len(base)
    squared_frequency = curl_norm_squared / (edge_field @ edge_field)
    gauss_error = np.max(abs(divergence))
    assert gauss_error < 1e-12
    return {"records": n, "radius": mesh.radius, "squares": square_count,
            "gauss_residual": float(gauss_error), "trial_frequency_squared_over_gK": float(squared_frequency),
            "trial_frequency_over_sqrt_gK": float(np.sqrt(squared_frequency)),
            "trial_frequency_times_radius_over_sqrt_gK": float(mesh.radius * np.sqrt(squared_frequency))}


def native_rewire_check(cp12):
    from itertools import combinations
    from scipy.sparse import coo_matrix

    n, count, cutoff = 4, 4, 1
    full, basis, lookup, _ = cp12.build(n, count, cutoff)
    fixed, basis_fixed, _, _ = cp12.build(n, count, cutoff, rewire=False)
    assert basis == basis_fixed
    rewire = (full - fixed).tocsr()
    edges = list(combinations(range(n), 2))
    cycle = [0, 1, 2, 3]
    links = [(0, 1), (1, 2), (2, 3), (0, 3)]
    graph = sum(1 << edges.index(pair) for pair in links)
    sea = sum(1 << (n + i) for i in range(len(edges)))
    initial = lookup[graph, sea, (0,) * (2 * len(edges))]
    rows, columns = [], []
    for i, state in enumerate(basis):
        target = cp12.wilson_vector(n, cycle, state)
        if target in lookup:
            rows.append(lookup[target])
            columns.append(i)
    wilson = coo_matrix((np.ones(len(rows)), (rows, columns)), shape=full.shape).tocsr()
    zero_flux = np.eye(1, len(basis), initial).ravel()
    defect = (rewire @ (wilson @ zero_flux)) - (wilson @ (rewire @ zero_flux))
    expected_norm = cp12.GAMMA * count * (len(edges) - count) / len(edges)
    assert abs(np.linalg.norm(defect) - expected_norm) < 1e-15
    vacuum_result = {"n": n, "links": count, "electric_cutoff": cutoff,
                     "commutator_on_vacuum_norm": float(np.linalg.norm(defect)),
                     "analytic_norm": float(expected_norm)}

    # Keep one square among the admitted graphs. A fifth edge can move among
    # every other pair. Compare actual rewire actions at nonzero loop flux.
    n, count, cutoff = 5, 5, 2
    edges = list(combinations(range(n), 2))
    graph = sum(1 << edges.index(pair) for pair in links)
    auxiliary = [i for i in range(len(edges)) if not (graph >> i & 1)]
    masks = [graph | (1 << i) for i in auxiliary]
    live, states, address, _ = cp12.build(n, count, cutoff, masks=masks)
    local, same_states, _, _ = cp12.build(n, count, cutoff, masks=masks, rewire=False)
    assert states == same_states
    rewire = (live - local).tocsr()
    sea = sum(1 << (n + i) for i in range(len(edges)))
    neutral = (graph | (1 << edges.index((0, 4))), sea, (0,) * (2 * len(edges)))
    occupied = address[cp12.wilson_vector(n, cycle, neutral)]
    rows, columns = [], []
    for i, state in enumerate(states):
        target = cp12.wilson_vector(n, cycle, state)
        if target in address:
            rows.append(address[target])
            columns.append(i)
    wilson = coo_matrix((np.ones(len(rows)), (rows, columns)), shape=live.shape).tocsr()
    prepared = np.eye(1, len(states), occupied).ravel()
    activity = np.linalg.norm(rewire @ prepared)
    commutator = np.linalg.norm(rewire @ (wilson @ prepared) - wilson @ (rewire @ prepared))
    assert activity > .05 and commutator < 1e-15
    return {"unrestricted_vacuum_control": vacuum_result,
            "fixed_present_square_nonzero_flux_control": {
                "n": n, "links": count, "electric_cutoff": cutoff,
                "allowed_graphs": len(masks), "native_rewire_action_norm": float(activity),
                "commutator_flux_one_to_two_norm": float(commutator),
            }}


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research-root", type=Path, default=ROOT.parent)
    parser.add_argument("--cp12-model", type=Path, required=True,
                        help="Exact attempt12/model.py from the CP-12 checkout at 7be83fc")
    parser.add_argument("--output", type=Path, default=ROOT / "results.json")
    args = parser.parse_args()
    root = args.research_root.resolve()
    model = import_source("continuum_model", root / "grut_covariant_organization_20261212" / "model.py")
    mesh = import_source("formed_mesh", root / "grut_formed_geometry_seam_20261210" / "seam.py")
    source = args.cp12_model.resolve()
    contents = source.read_bytes()
    git_header = f"blob {len(contents)}".encode() + bytes([0])
    if hashlib.sha1(git_header + contents).hexdigest() != "c41b5d28485a2b962ccfa2c989ba3fccceb4918e":
        raise ValueError("Supply the pinned CP-12 model from 7be83fc")
    cp12 = import_source("native_cp12_model", source)

    report = {"protocol_sha256": hashlib.sha256((ROOT / "PROTOCOL.md").read_bytes()).hexdigest()}
    report["classical"] = classical_cell()
    print("Closed classical comparison passed", flush=True)
    low, low_curve = quantum_cell(48, 18)
    high, high_curve = quantum_cell(64, 24)
    discrepancy = float(np.max(abs(low_curve - high_curve)))
    report["quantum"] = {"first": low, "refined": high, "maximum_curve_cutoff_delta": discrepancy,
                         "initial_cutoff_gate_passed": discrepancy < 1e-3}
    print("Initial compact quantum convergence", discrepancy, flush=True)
    better, better_curve = quantum_cell(80, 32)
    final, final_curve = quantum_cell(96, 40)
    refined_discrepancy = float(np.max(abs(better_curve - final_curve)))
    assert refined_discrepancy < 1e-3 and final["peak_stress_difference_over_initial"] > 1e-3
    report["quantum"]["followup"] = {
        "protocol_sha256": hashlib.sha256((ROOT / "REGULATOR.md").read_bytes()).hexdigest(),
        "first": better, "refined": final, "maximum_curve_cutoff_delta": refined_discrepancy,
        "previous_to_new_cutoff_delta": float(np.max(abs(high_curve - better_curve))),
    }
    print("Refined compact quantum convergence", refined_discrepancy, flush=True)
    report["expansion"] = cosmic_response(model)
    print("Expanding and released stress comparisons passed", flush=True)
    report["connected_gauge"] = []
    for n in mesh.SIZES:
        result = gauge_bound(mesh, n)
        report["connected_gauge"].append(result)
        print("Grown support", result, flush=True)
    bounds = [row["trial_frequency_squared_over_gK"] for row in report["connected_gauge"]]
    assert bounds[0] > bounds[1] > bounds[2]
    report["native_rewire"] = native_rewire_check(cp12)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Wrote {args.output}", flush=True)


if __name__ == "__main__":
    run()
