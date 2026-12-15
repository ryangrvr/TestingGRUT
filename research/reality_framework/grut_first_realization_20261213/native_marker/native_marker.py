"""Native charge transfer and formed-support port-marker tests."""

import argparse
from collections import deque
import hashlib
import importlib.util
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm
from scipy.sparse import diags

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "seam_transport"))
from seam_transport import crossing_plaquettes, edge_cut, grow, optical_angle
import seam


PINNED_BLOB = "c41b5d28485a2b962ccfa2c989ba3fccceb4918e"
IDENTITY = np.eye(3)
CUTOFFS = (2, 4)
TIMES_OVER_SPACING = (0.12, 0.06, 0.03)
SHEAR = 0.2
WAVENUMBER = 3.0


def load_cp12(path):
    data = path.read_bytes()
    blob = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
    if blob != PINNED_BLOB:
        raise ValueError(f"Expected pinned CP-12 blob {PINNED_BLOB}, received {blob}")
    spec = importlib.util.spec_from_file_location("native_cp12", path)
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    return model


def charge_shift(model, state, source, receiver, edge_id):
    mask, bits, flux = state
    i, j = edge_id[tuple(sorted((source, receiver)))]
    moved = model.hop(bits, receiver, source)
    if moved is None:
        return None
    new_bits, sign = moved
    flux = list(flux)
    along = int(receiver < source)
    flux[2 * i + along] -= 1
    flux[2 * i + 1 - along] += 1
    edge_occupied = (bits >> j) & 1
    coefficient = -(1 - 2 * edge_occupied) * sign * model.HOP**2
    return (mask, new_bits, tuple(flux)), coefficient, edge_occupied


def charge_cell(model, n, edges, cutoff):
    edge_labels = list(itertools.combinations(range(n), 2))
    edge_id = {edge: (i, n + i) for i, edge in enumerate(edge_labels)}
    mask = sum(1 << edge_id[e][0] for e in edges)
    matrix, states, lookup, _ = model.build(n, len(edges), cutoff, masks=[mask], rewire=False)
    two = (matrix @ matrix).tocsc()
    compared, at_boundary = np.zeros(2, dtype=int), np.zeros(2, dtype=int)
    error = 0.0
    for column, state in enumerate(states):
        ind = two.indices[two.indptr[column]:two.indptr[column + 1]]
        val = two.data[two.indptr[column]:two.indptr[column + 1]]
        outputs = {states[k][1]: (states[k], v) for k, v in zip(ind, val) if v != 0 and states[k][1] != state[1]}
        for i, j in edges:
            for src, dst in ((i, j), (j, i)):
                prediction = charge_shift(model, state, src, dst, edge_id)
                if prediction is None:
                    continue
                target, coefficient, occ = prediction
                matches = [(states[k], v) for k, v in zip(ind, val) if states[k][1] == target[1] and v != 0]
                if target in lookup:
                    assert len(matches) == 1 and outputs[target[1]][0] == target
                    error = max(error, abs(matches[0][1] - coefficient))
                    compared[occ] += 1
                else:
                    assert not matches
                    at_boundary[occ] += 1
    assert error < 1e-13
    row = {
        "cutoff": cutoff, "physical_basis_dimension": len(states),
        "checked_empty_and_filled_leg_counts": compared.tolist(),
        "excluded_cutoff_moves_empty_and_filled": at_boundary.tolist(),
        "max_H2_coefficient_error": error,
    }

    if n == 2:
        i = next(k for k, state in enumerate(states) if state[1] & 1)
        j = next(k for k, state in enumerate(states) if state[1] & 2)
        d = model.COST + 2 * model.MASS + model.ELECTRIC / 2
        c = model.COST
        half = (d - c) / 2
        frequency = math.sqrt(half**2 + 2 * model.HOP**2)
        bright = np.exp(-1j * (d + c) / 2) * (math.cos(frequency) - 1j * half * np.sinc(frequency / math.pi))
        expected = (np.exp(-1j * d) - bright) / 2
        observed = expm(-1j * matrix.toarray())[j, i]
        assert abs(observed - expected) < 1e-13
        row["one_edge_probability_at_time_one"] = float(abs(observed)**2)
        row["one_edge_time_one_amplitude_error"] = float(abs(observed - expected))
        return row

    pendant = edge_id[(0, 4)][0]
    occupations = ((1 << len(edge_labels)) - 1) << n
    occupations = (occupations ^ (1 << (n + pendant))) | 1
    electric = [0] * (2 * len(edge_labels))
    electric[2 * pendant] = 1
    base = (mask, occupations, tuple(electric))
    cycle = [0, 1, 2, 3]
    shifted = model.wilson_vector(n, cycle, base)
    assert base in lookup and shifted in lookup
    arms = []

    def transfer_on_path(state, intermediate):
        stage, _, _ = charge_shift(model, state, 0, intermediate, edge_id)
        result, _, _ = charge_shift(model, stage, intermediate, 2, edge_id)
        return result

    for sign in (+1, -1):
        initial = np.zeros(len(states), dtype=complex)
        initial[lookup[base]] = 1 / math.sqrt(2)
        initial[lookup[shifted]] = np.exp(1j * sign * math.pi / 3) / math.sqrt(2)
        paths = np.zeros((len(states), 2), dtype=complex)
        for state in (base, shifted):
            for k, intermediate in enumerate((1, 3)):
                target = transfer_on_path(state, intermediate)
                paths[lookup[target], k] += initial[lookup[state]]
        assert transfer_on_path(base, 3) == transfer_on_path(shifted, 1)
        raw = initial
        for _ in range(4):
            raw = matrix @ raw
        target_bits = occupations ^ 1 ^ (1 << 2)
        actual = raw * np.array([state[1] == target_bits for state in states])
        expected = 5 * model.HOP**4 * paths.sum(axis=1)
        error = np.linalg.norm(actual - expected)
        assert error < 1e-12
        phase = np.vdot(paths[:, 1], paths[:, 0])
        assert abs(phase - np.exp(1j * sign * math.pi / 3) / 2) < 1e-13
        arms.append({
            "phase_sign": sign, "relative_path_phase_real": float(phase.real),
            "relative_path_phase_imag": float(phase.imag),
            "charge_t8_arrival_coefficient": float((np.linalg.norm(actual) / math.factorial(4))**2),
            "max_H4_path_residual": float(error),
        })
    row["square_phase_arms"] = arms
    return row


def rulers(mesh, site, scaled_operator):
    # Mass and massless normal generators have separate onsite terms.
    loaded = scaled_operator + mesh.h**2 * diags(np.ones(mesh.n))
    left, right = mesh.i, mesh.j
    measured = -np.asarray(scaled_operator[left, right]).ravel()
    massive = -np.asarray(loaded[right, left]).ravel()
    discrepancy = float(np.max(np.abs(measured - massive)))
    assert discrepancy < 1e-12
    directions = np.argmax(np.abs(mesh.x[right] - mesh.x[left]), axis=1)
    weights = np.zeros((mesh.n, 6))
    weights[left, directions] = measured
    weights[right, directions + 3] = massive
    compass = np.column_stack([mesh.outgoing, mesh.incoming])
    anchor = int(np.argmax(np.linalg.norm(mesh.x, axis=1)))
    assert site[anchor] == 1
    answer = np.full(mesh.n, np.nan)
    answer[anchor] = 1
    queue = deque([anchor])
    cycle_error = 0.0
    while queue:
        vertex = queue.popleft()
        for port, neighbor in enumerate(compass[vertex]):
            if neighbor < 0:
                continue
            value = 2 * weights[vertex, port] - answer[vertex]
            if np.isnan(answer[neighbor]):
                answer[neighbor] = value
                queue.append(neighbor)
            else:
                cycle_error = max(cycle_error, abs(answer[neighbor] - value))
    assert cycle_error < 1e-12 and np.all(np.isfinite(answer))
    return answer, {
        "homogeneous_anchor": anchor,
        "probe_weight_disagreement": discrepancy,
        "path_reconstruction_error": cycle_error,
        "max_site_error_to_archived_law": float(np.max(np.abs(answer - site))),
    }


def marker_blocks(ports, matrix, sources, targets):
    result = np.zeros((len(sources), 3, 3))
    for r, r_sign in enumerate((1, -1)):
        for c, c_sign in enumerate((1, -1)):
            row, col = np.broadcast_arrays(ports[targets, r, :, None], ports[sources, c, None, :])
            block = np.asarray(matrix[row.ravel(), col.ravel()]).reshape(row.shape)
            result -= r_sign * c_sign * block / 2
    return result


def polar(blocks):
    u, s, vt = np.linalg.svd(blocks)
    rotation = u @ vt
    assert np.all(np.linalg.det(rotation) > 0.99) and np.min(s) > 0.1
    return rotation


def phase_matrix(displacement, gradient):
    wedge = gradient[..., :, None] * displacement[..., None, :] - displacement[..., :, None] * gradient[..., None, :]
    perpendicular = np.cross(displacement, gradient)
    angle = np.linalg.norm(perpendicular, axis=-1)[..., None, None]
    return IDENTITY + np.sinc(angle / np.pi) * wedge + 0.5 * np.sinc(angle / (2 * np.pi))**2 * (wedge @ wedge)


def xy_angle(rotation):
    return np.arctan2(rotation[..., 1, 0] - rotation[..., 0, 1], rotation[..., 0, 0] + rotation[..., 1, 1])


def rotation_angles(rotation):
    sine = np.linalg.norm(np.stack([
        rotation[..., 2, 1] - rotation[..., 1, 2],
        rotation[..., 0, 2] - rotation[..., 2, 0],
        rotation[..., 1, 0] - rotation[..., 0, 1],
    ], axis=-1), axis=-1) / 2
    cosine = (np.trace(rotation, axis1=-2, axis2=-1) - 1) / 2
    return np.arctan2(sine, cosine)


def marker_loops(mesh, loops, ports, optical, bare, ruler):
    gradient = mesh.gradient(-0.5 * np.log(ruler))
    nodes, weights = np.polynomial.legendre.leggauss(16)
    result = [np.broadcast_to(IDENTITY, (len(loops), 3, 3)) for _ in range(4)]
    for leg in range(4):
        source, target = loops[:, leg], loops[:, (leg + 1) % 4]
        dx = mesh.x[target] - mesh.x[source]
        marker = polar(marker_blocks(ports, optical, source, target))
        unit = polar(marker_blocks(ports, bare, source, target))
        inferred = phase_matrix(dx, (gradient[source] + gradient[target]) / 2)
        x = mesh.x[source, None, :] + dx[:, None, :] * (nodes[None, :, None] + 1) / 2
        chi, grad = seam.smooth_profile(x)
        grad_sigma = -seam.availability_prime(chi)[..., None] * grad / (2 * seam.availability(chi)[..., None])
        reference = phase_matrix(dx, np.sum(grad_sigma * weights[None, :, None], axis=1) / 2)
        result = [factor @ previous for factor, previous in zip((unit, marker, inferred, reference), result)]
    return result


def dipoles(ports_at_sites, count):
    fields = np.zeros((count, len(ports_at_sites) * 3))
    cols = np.arange(fields.shape[1])
    fields[ports_at_sites[:, 0, :].ravel(), cols] = 1 / math.sqrt(2)
    fields[ports_at_sites[:, 1, :].ravel(), cols] = -1 / math.sqrt(2)
    return fields


def direct_block_and_time_replay(mesh, chi, ports, corners, matrix, expected):
    source = dipoles(ports[corners], mesh.n)
    target = dipoles(ports[np.roll(corners, -1)], mesh.n)
    values = []
    for column in range(source.shape[1]):
        load = np.column_stack([source[:, column], np.zeros(mesh.n), chi])
        acceleration = -mesh.h**2 * seam.force_gradient(mesh, load, 1.)[:, 0]
        step = column // 3
        values.append(target[:, 3 * step:3 * step + 3].T @ acceleration)
    observed = np.asarray(values).reshape(4, 3, 3).transpose(0, 2, 1)
    error = float(np.max(np.abs(observed - expected)))
    assert error < 2e-13
    comparisons = []
    for tau in TIMES_OVER_SPACING:
        term = source.copy()
        propagated = source.copy()
        for n in range(1, 9):
            term = (-tau**2 / (2 * n * (2 * n - 1))) * (matrix @ term)
            propagated += term
        read = 2 / tau**2 * (target.T @ propagated)
        blocks = [read[3 * e:3 * e + 3, 3 * e:3 * e + 3] for e in range(4)]
        rotation = IDENTITY
        for edge in polar(blocks):
            rotation = edge @ rotation
        comparisons.append({
            "time_over_chart_spacing": tau,
            "angle": float(xy_angle(rotation)),
            "max_block_error_from_initial_acceleration": float(np.max(np.abs(blocks - expected))),
        })
    return error, comparisons


def shear_control(mesh, chi, chi_coefficient, ports, corners):
    center = mesh.center
    x, y, _ = mesh.x.T
    n = chi_coefficient[center]
    pullback = IDENTITY.copy()
    pullback[0, 1] = SHEAR
    inverse_metric = n * np.linalg.inv(pullback.T @ pullback)
    diagonal = np.diag(inverse_metric)
    direction = np.argmax(np.abs(mesh.x[mesh.j] - mesh.x[mesh.i]), axis=1)
    axis_operator = mesh.h**2 * mesh.laplacian(diagonal[direction])
    modes = np.column_stack([np.cos(WAVENUMBER * mesh.x[:, k]) for k in range(3)])
    calib = np.asarray(axis_operator[center] @ modes).ravel() / (2 * (1 - math.cos(WAVENUMBER * mesh.h)))
    assert np.max(np.abs(calib - diagonal)) < 1e-11
    p = WAVENUMBER / math.sqrt(2)
    held_out = np.column_stack([np.cos(p * (x + y)), np.cos(p * (x - y))])
    scored = np.asarray(axis_operator[center] @ held_out).ravel() / mesh.h**2
    up, down = mesh.outgoing[center, 0], mesh.incoming[center, 0]
    corner_indices = [mesh.outgoing[up, 1], mesh.incoming[up, 1], mesh.outgoing[down, 1], mesh.incoming[down, 1]]
    derivative = np.array([1, -1, -1, 1]) @ held_out[corner_indices] / (4 * mesh.h**2)
    tensor = scored - 2 * inverse_metric[0, 1] * derivative
    measured_offdiag = (tensor[0] - tensor[1]) / (4 * (math.sin(mesh.h * p) / mesh.h)**2)
    assert abs(measured_offdiag - inverse_metric[0, 1]) < 1e-12
    rotations = polar(marker_blocks(ports, axis_operator, corners, np.roll(corners, -1)))
    bracket = seam.shear_test(mesh, chi, True)["residual_over_integral_Na"]
    return {
        "simple_ruler_shear": SHEAR,
        "fitted_diagonal": calib.tolist(),
        "ruler_offdiagonal": float(inverse_metric[0, 1]),
        "held_out_mode_squared_frequencies_axial": scored.tolist(),
        "held_out_mode_squared_frequencies_tensor_control": tensor.tolist(),
        "tensor_control_offdiagonal_from_mode_split": float(measured_offdiag),
        "maximum_calibrated_axial_link_marker_angle": float(rotation_angles(rotations).max()),
        "archived_normal_shift_residual": bracket,
        "normal_shift_with_offdiagonal_slope_control": float(bracket + measured_offdiag / (n * SHEAR)),
    }


def formed_case(mesh, expected_growth):
    assert mesh.growth == expected_growth
    chi, _ = seam.smooth_profile(mesh.x)
    a = seam.availability(chi)
    weighted = mesh.h**2 * mesh.laplacian((a[mesh.i] + a[mesh.j]) / 2)
    bare = mesh.h**2 * mesh.laplacian(np.ones(len(mesh.i)))
    calibrated, ruler_info = rulers(mesh, a, weighted)
    _, _, _, left, right = edge_cut(mesh)
    pq = crossing_plaquettes(mesh, left, right)
    all_loops = np.concatenate(pq)
    loops = all_loops[np.all(mesh.deg[all_loops] == 6, axis=1)]
    ports = np.stack([mesh.outgoing, mesh.incoming], axis=1)
    products = marker_loops(mesh, loops, ports, weighted, bare, calibrated)
    origin = mesh.incoming[mesh.center, 0]
    in_plane = np.all(np.abs(mesh.x[loops][:, :, 2]) < 1e-12, axis=1)
    candidates = np.flatnonzero((loops[:, 0] == origin) & (loops[:, 1] == mesh.center) & in_plane)
    assert len(candidates) == 1
    central = candidates[0]
    corners = loops[central]
    bare_turn, marker_turn, inferred_turn, exact_turn = [float(xy_angle(p[central])) for p in products]
    assert abs(exact_turn - optical_angle(mesh.x[corners], 32)) < 1e-13
    blocks = marker_blocks(ports, weighted, corners, np.roll(corners, -1))
    error, comparisons = direct_block_and_time_replay(mesh, chi, ports, corners, weighted, blocks)
    delta = products[1] @ np.swapaxes(products[3], -1, -2)
    result = {
        "growth": mesh.growth,
        "all_crossing_plaquettes": len(all_loops),
        "complete_marker_plaquettes": len(loops),
        "max_absolute_bare_holonomy": float(rotation_angles(products[0]).max()),
        "max_native_marker_vs_optical_angle_error": float(rotation_angles(delta).max()),
        "rulers": ruler_info,
        "central": {
            "bare_angle": bare_turn, "marker_angle": marker_turn,
            "independently_reconstructed_ruler_angle": inferred_turn,
            "smooth_optical_ruler_angle": exact_turn,
            "alternative_spatial_ruler_angle": -0.5 * exact_turn,
            "marker_over_optical_angle": marker_turn / exact_turn,
            "marker_angles_from_finite_time_transport": comparisons,
            "central_initial_block_error": error,
        },
        "shear": shear_control(mesh, chi, calibrated, ports, corners),
    }
    print(f"Checked marker, ruler and shear on {mesh.n:,} formed records", file=sys.stderr, flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cp12-model", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    model = load_cp12(args.cp12_model)
    charges = []
    for cutoff in CUTOFFS:
        charges.append({
            "one_edge": charge_cell(model, 2, [(0, 1)], cutoff),
            "square_and_pendant": charge_cell(model, 5, [(0, 1), (0, 3), (0, 4), (1, 2), (2, 3)], cutoff),
        })
    archive = json.loads((HERE.parent / "seam_transport" / "results.json").read_text())["grown_supports"]
    formed = [formed_case(grow(case["growth"]["n"]), case["growth"]) for case in archive]
    args.output.write_text(json.dumps({"charge": charges, "formed": formed}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
