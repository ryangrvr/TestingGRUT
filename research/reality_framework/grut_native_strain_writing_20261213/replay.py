"""Held CP-12 Wilson quadrature and physically restricted formation inputs."""

from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

cp12 = None


N = 5
Q = 5
EDGES = list(combinations(range(N), 2))
M = len(EDGES)
SQUARE = [0, 1, 2, 3]
TARGET_EDGES = [(0, 1), (1, 2), (2, 3), (0, 3), (0, 4)]
SOURCE_EDGES = [(0, 1), (1, 2), (0, 2), (0, 3), (0, 4)]
TARGET = sum(1 << EDGES.index(e) for e in TARGET_EDGES)
SOURCE = sum(1 << EDGES.index(e) for e in SOURCE_EDGES)
SEA = ((1 << M) - 1) << N
VACUUM = (SOURCE, SEA, (0,) * (2 * M))
MIRROR = [0, 3, 2, 1, 4]


def reflect(state):
    mask, bits, fields = state
    target_mask = 0
    target_flux = [0] * (2 * M)
    permutation = MIRROR.copy()
    reversed_edges = []
    for e, (i, j) in enumerate(EDGES):
        a, b = MIRROR[i], MIRROR[j]
        f = EDGES.index(tuple(sorted((a, b))))
        permutation.append(N + f)
        if (mask >> e) & 1:
            target_mask |= 1 << f
        reversed_ = a > b
        target_flux[2*f] = fields[2*e + int(reversed_)]
        target_flux[2*f+1] = fields[2*e + int(not reversed_)]
        if reversed_ and (bits >> (N+e)) & 1:
            reversed_edges.append(e)
    occupied = [permutation[i] for i in range(N+M) if (bits >> i) & 1]
    inversions = sum(a > b for a, b in combinations(occupied, 2))
    destination = (target_mask, sum(1 << i for i in occupied), tuple(target_flux))
    return destination, (-1)**(inversions + len(reversed_edges))


def held(cutoff):
    h, states, index, _ = cp12.build(N, Q, cutoff, masks=[TARGET], rewire=False)
    rows, columns = [], []
    flipped, parity = [], []
    for i, state in enumerate(states):
        changed = cp12.wilson_vector(N, SQUARE, state)
        if changed in index:
            rows.append(index[changed])
            columns.append(i)
        reflected, sign = reflect(state)
        flipped.append(index[reflected])
        parity.append(sign)
    shift = coo_matrix((np.ones(len(rows)), (rows, columns)), shape=h.shape).tocsr()
    sin_real = (shift - shift.T) / 2
    initial_direction = np.random.default_rng(12013).normal(size=h.shape[0])
    values, vectors = eigsh(h, k=16, which="SA", tol=1e-12, v0=initial_direction)
    order = np.argsort(values)
    values, vectors = values[order], vectors[:, order]
    ground = vectors[:, 0]
    sine = sin_real @ ground
    weights = abs(vectors.T @ sine)**2
    mode = int(np.argmax(weights))
    excited = vectors[:, mode]
    mirror = np.array(parity)
    parity_g = np.vdot(ground[flipped] * mirror, ground).real
    parity_e = np.vdot(excited[flipped] * mirror, excited).real
    assert abs(abs(parity_g) - 1) < 1e-10 and abs(parity_e + parity_g) < 1e-10
    return h, states, index, ground, excited, sin_real, values[0], values[mode] - values[0], weights[mode] / (sine @ sine)


def emissions(state):
    mask, bits, fields = state
    for e, (i, j) in enumerate(EDGES):
        if not (mask >> e) & 1:
            continue
        for endpoint, vertex in enumerate((i, j)):
            moved = cp12.hop(bits, vertex, N + e)
            if moved is None:
                continue
            occupation, _ = moved
            flow = list(fields)
            flow[2*e+endpoint] += 1
            yield (mask, occupation, tuple(flow)), (EDGES[e], vertex)


def families():
    first = {state: (action,) for state, action in emissions(VACUUM)}
    second = {
        terminal: tuple(sorted(path + (action,)))
        for state, path in first.items()
        for terminal, action in emissions(state)
    }
    return [{VACUUM: ()}, first, second]


def switch_amplitude(state, index, ground, excited):
    pivot = EDGES.index((0, 2))
    _, bits, legs = state
    if legs[2*pivot] or legs[2*pivot+1] or not (bits >> (N+pivot)) & 1:
        return [0., 0.]
    address = index.get((TARGET, bits, legs))
    if address is None:
        return [0., 0.]
    return list(-cp12.GAMMA / M * np.array([ground[address], excited[address]]))


def choose_inputs(index, ground, excited):
    candidates = []
    for family in families():
        rows = []
        for state, actions in family.items():
            g, e = switch_amplitude(state, index, ground, excited)
            rows.append({"state": state, "actions": actions, "ground": g, "excited": e,
                         "coefficient": 2 * abs(g*e)})
        candidates.append(sorted(rows, key=lambda x: (-x["coefficient"], x["state"])))
    return candidates


def native_leg(states, index, edge, leg):
    rows, columns, values = [], [], []
    e = EDGES.index(edge)
    vertex = edge[leg]
    for i, (_, bits, fields) in enumerate(states):
        moved = cp12.hop(bits, vertex, N+e)
        if moved is None:
            continue
        occupation, sign = moved
        phase = list(fields)
        phase[2*e+leg] += 1
        lookup = index.get((TARGET, occupation, tuple(phase)))
        if lookup is not None:
            rows.extend((i, lookup))
            columns.extend((lookup, i))
            values.extend(((-1)**leg * cp12.HOP * sign,) * 2)
    return coo_matrix((values, (rows, columns)), shape=(len(states), len(states))).tocsr()


def static_sources(states, index, ground, excited, sin_real, gap):
    sine_action = sin_real @ ground
    energies = {}
    hop = {}
    for edge in TARGET_EDGES:
        e = EDGES.index(edge)
        for leg in (0, 1):
            energies[edge, leg] = np.array([state[2][2*e+leg]**2 / 2 for state in states])
            hop[edge, leg] = native_leg(states, index, edge, leg)

    def diagonal(label, vector):
        action = vector * ground
        return {"name": label, "line_matrix_element_abs": float(abs(excited @ action)),
                "current_susceptibility": float(-2 * action @ sine_action / gap)}

    def hopping(label, operator):
        action = operator @ ground
        return {"name": label, "line_matrix_element_abs": float(abs(excited @ action)),
                "current_susceptibility": float(-2 * action @ sine_action / gap)}

    first, mirror = (0, 1), (0, 3)
    second, twin = (2, 3), (1, 2)
    whole = lambda edge: energies[edge, 0] + energies[edge, 1]
    whole_hop = lambda edge: hop[edge, 0] + hop[edge, 1]
    return [
        diagonal("opposite-pair electric stiffness", whole(first)+whole(second)-whole(mirror)-whole(twin)),
        diagonal("root-edge electric difference", whole(first)-whole(mirror)),
        diagonal("root-endpoint electric difference", energies[first,0]-energies[mirror,0]),
        diagonal("far-endpoint electric difference", energies[first,1]-energies[mirror,1]),
        diagonal("vertex mass difference", np.array([((x[1] >> 1) & 1) - ((x[1] >> 3) & 1) for x in states])),
        hopping("opposite-pair hopping shear", whole_hop(first)+whole_hop(second)-whole_hop(mirror)-whole_hop(twin)),
        hopping("root-edge hopping difference", whole_hop(first)-whole_hop(mirror)),
        hopping("root-endpoint hopping difference", hop[first,0]-hop[mirror,0]),
        hopping("far-endpoint hopping difference", hop[first,1]-hop[mirror,1]),
    ]

def endpoint_control(h, states, ground, excited, sin_real, gap):
    e, f = [EDGES.index(pair) for pair in ((0, 1), (0, 3))]
    field = np.array([x[2] for x in states], dtype=float)
    source = (field[:, 2*e]**2 - field[:, 2*e+1]**2
              - field[:, 2*f]**2 + field[:, 2*f+1]**2) / 2
    neutral = np.array([x[1] == SEA for x in states])
    assert not np.any(source[neutral])
    susceptibility = -2 * (source * ground) @ (sin_real @ ground) / gap
    output = []
    from scipy.sparse import diags

    for strain in (-.05, -.01, 0., .01, .05):
        loaded = h + diags(strain * source)
        _, modes = eigsh(loaded, k=1, which="SA", tol=1e-12, v0=ground)
        state = modes[:, 0]
        wilson_sine = np.vdot(state, -1j * (sin_real @ state)).real
        current = -2 * strain * (source * state) @ (sin_real @ state) / gap
        ground_amplitude, excited_amplitude = ground @ state, excited @ state
        output.append({"electric_coefficient": strain, "sine": float(wilson_sine),
                       "current": float(current),
                       "released_two_level_contrast": float(2 * abs(ground_amplitude * excited_amplitude))})
    index = {state:i for i,state in enumerate(states)}
    hopping = native_leg(states, index, (0, 1), 0) - native_leg(states, index, (0, 3), 0)
    hop_release = []
    for strain in (-.05, .05):
        _, modes = eigsh(h+strain*hopping, k=1, which="SA", tol=1e-12, v0=ground)
        state = modes[:, 0]
        hop_release.append({
            "hopping_coefficient": strain,
            "static_current": float(-2 * strain * (hopping @ state) @ (sin_real @ state) / gap),
            "released_two_level_contrast": float(2 * abs((ground @ state) * (excited @ state))),
        })
    return {"line_overlap_abs": float(abs(excited @ (source * ground))),
            "commutator_static_slope": float(susceptibility),
            "loaded": output, "hopping_release": hop_release}


def square_masks():
    masks = set()
    for quad in combinations(range(N), 4):
        for a, b, c in ((quad[1], quad[2], quad[3]), (quad[1], quad[3], quad[2]),
                        (quad[2], quad[1], quad[3])):
            cycle = [quad[0], a, b, c]
            masks.add(sum(1 << EDGES.index(tuple(sorted(pair)))
                          for pair in zip(cycle, cycle[1:] + cycle[:1])))
    return masks


def lanczos(h, initial, sampled, times, order, full_checkpoints):
    from scipy.linalg import eigh_tridiagonal
    from scipy.integrate import simpson

    diag = np.zeros(order)
    betas = np.zeros(order)
    probe = np.zeros((len(sampled), order))
    previous = np.zeros(initial.shape)
    current = initial.copy()
    for j in range(order):
        probe[:, j] = current[sampled]
        direction = h @ current
        if j:
            direction -= betas[j-1] * previous
        diag[j] = current @ direction
        direction -= diag[j] * current
        betas[j] = np.linalg.norm(direction)
        previous, current = current, direction / betas[j]

    values, modal_basis = eigh_tridiagonal(diag, betas[:-1], lapack_driver="stev")
    spectral_coeff = modal_basis[0, :, None] * np.exp(-1j * values[:, None] * times[None, :])
    columns = modal_basis @ spectral_coeff
    amplitudes = probe @ columns
    fine = np.linspace(0., times[-1], 4097)
    obstruction = (modal_basis[-1] * modal_basis[0]) @ np.exp(-1j * values[:, None] * fine)
    integral_estimate = betas[-1] * simpson(abs(obstruction), x=fine)

    # Rebuild the same recurrence to score the full state at the held-out end.
    # The stored screen of projections keeps memory linear in the Hilbert size.
    full = np.zeros((len(full_checkpoints), len(initial)), dtype=complex)
    previous = np.zeros(initial.shape)
    current = initial.copy()
    checkpoints = columns[:, full_checkpoints]
    for j in range(order):
        full += checkpoints[j, :, None] * current
        if j != order - 1:
            direction = h @ current
            if j:
                direction -= betas[j-1] * previous
            direction -= diag[j] * current
            previous, current = current, direction / betas[j]
    error = np.max(np.abs(np.sum(abs(full)**2, axis=1)-1))
    return amplitudes, full, float(integral_estimate), float(error)


def experiment(cutoff, order):
    held_h, held_states, held_index, g0, e0, sine, energy, gap, weight = held(cutoff)
    candidates = choose_inputs(held_index, g0, e0)
    frozen = {"gap": float(gap), "ground_energy": float(energy), "line_weight": float(weight),
              "local_sources": static_sources(held_states, held_index, g0, e0, sine, gap),
              "endpoint_control": endpoint_control(held_h, held_states, g0, e0, sine, gap)}
    selected = []
    for family in candidates:
        peak = family[0]["coefficient"]
        ties = [row for row in family if peak - row["coefficient"] < max(1e-16, peak * 1e-10)]
        row = dict(min(ties, key=lambda row: row["actions"]))
        row["ties"] = [x["actions"] for x in ties]
        selected.append(row)
    print("Held mode", cutoff, gap, "and selections", [r["actions"] for r in selected], flush=True)

    h, states, locator, _ = cp12.build(N, Q, cutoff)
    print("Built full native model", cutoff, h.shape, "connections", h.nnz, flush=True)
    shapes = np.fromiter((s[0] for s in states), dtype=int, count=len(states))
    families_by_state = [list(family) for family in families()]
    tests = list(dict.fromkeys(
        [state for part in families_by_state for state in part] + [reflect(row["state"])[0] for row in selected]
    ))
    coordinates = np.array([locator[s] for s in tests])
    test_index = {state: j for j, state in enumerate(tests)}
    family_indices = [[test_index[s] for s in part] for part in families_by_state]
    target = np.array([locator[s] for s in held_states])
    p_square = sum(1 << EDGES.index(tuple(sorted(pair)))
                   for pair in zip(SQUARE, SQUARE[1:] + SQUARE[:1]))
    no_square = np.array([not any(((mask & square) == square) for square in square_masks())
                          for mask in range(1 << M)])[shapes]
    no_target_square = (shapes & p_square) != p_square
    h_diag = h.diagonal()
    for row in selected:
        here, mirror = locator[row["state"]], locator[reflect(row["state"])[0]]
        assert abs(h_diag[here] - h_diag[mirror]) < 1e-15
        row["energy"] = float(h_diag[here])
    del states, locator, h_diag, shapes
    import gc
    gc.collect()

    times = np.linspace(0, 12, 49)
    full_checkpoints = [24, 36, 48]
    amplitudes, terminal, errors, norms = [], [], [], []
    for label, v in (("ground", g0), ("excited", e0)):
        start = np.zeros(h.shape[0])
        start[target] = v
        filtered, end, residual, norm = lanczos(h, start, coordinates, times, order, full_checkpoints)
        print("Propagated", cutoff, label, residual, norm, flush=True)
        amplitudes.append(filtered)
        terminal.append(end)
        errors.append(residual)
        norms.append(norm)
    del h
    g, e = amplitudes
    g[:, 0] = 0
    e[:, 0] = 0

    for row in selected:
        i, j = test_index[row["state"]], test_index[reflect(row["state"])[0]]
        ag, ae = g[i], e[i]
        square_ground, square_excited = abs(ag)**2, abs(ae)**2
        probability = square_ground + square_excited
        contrast = 2 * abs(ag * ae)
        conditioned = np.divide(contrast, probability, where=probability > 0,
                                out=np.zeros_like(contrast))
        symmetry = np.max(abs(ag*ae.conj() + g[j]*e[j].conj()))
        row.update({
            "peak_joint_contrast": float(np.max(contrast)),
            "peak_joint_time": float(times[np.argmax(contrast)]),
            "terminal_joint_contrast": float(contrast[-1]),
            "peak_excited_probability": float(np.max(square_excited)),
            "peak_conditional_contrast": float(np.max(conditioned)),
            "terminal_conditional_contrast": float(conditioned[-1]),
            "terminal_two_level_probability": float(probability[-1]),
            "mirror_coherence_defect": float(symmetry),
        })

    def ceiling(g, e):
        gg = np.linalg.norm(g, axis=0)
        ee = np.linalg.norm(e, axis=0)
        inner = np.abs(np.sum(g.conj() * e, axis=0))
        return gg*ee + inner

    cap = {}
    for name, allowed in (("all_square_free", no_square), ("no_target_square", no_target_square)):
        sg, se = [u[:, allowed].T for u in terminal]
        cap[name] = [
            {"time": float(times[i]), "ground_escape_probability": float(np.sum(abs(sg[:,j])**2)),
             "excited_escape_probability": float(np.sum(abs(se[:,j])**2)),
             "escape_amplitude_overlap": float(abs(np.vdot(sg[:,j], se[:,j]))),
             "joint_ceiling": float(ceiling(sg[:,j], se[:,j]))}
            for j,i in enumerate(full_checkpoints)
        ]
    cap["local_emission_spans"] = [
        {"initial_charges": k, "support": len(part),
         "peak_joint_ceiling": float(np.max(ceiling(g[part], e[part]))),
         "terminal_joint_ceiling": float(ceiling(g[part,-1], e[part,-1]))}
        for k, part in enumerate(family_indices)
    ]
    return {"cutoff": cutoff, "lanczos_order": order, "basis_dimension": terminal[0].shape[1],
            "estimated_error_by_target": errors, "terminal_norm_error_by_target": norms,
            "frozen": frozen, "preparations": selected, "ceilings": cap}


def short_paths(cutoff):
    _, held_states, held_index, ground, excited, _, _, _, _ = held(cutoff)
    target_vacuum = np.eye(1, len(held_states), held_index[TARGET, SEA, (0,) * (2 * M)]).ravel()
    new_edge = (2, 3)
    contributions = [
        float(excited @ (native_leg(held_states, held_index, new_edge, leg) @ target_vacuum))
        for leg in (0, 1)
    ]
    h, basis, index, _ = cp12.build(N, Q, cutoff, masks=[SOURCE, TARGET])
    coordinates = [index[state] for state in held_states]
    phi = np.eye(1, len(basis), index[VACUUM]).ravel()
    first = h @ phi
    g_one = ground @ first[coordinates]
    e_one = excited @ first[coordinates]
    e_two = excited @ (h @ first)[coordinates]
    prediction = cp12.GAMMA / M * sum(contributions)
    assert abs(e_one) < 1e-13
    assert abs(e_two - prediction) < 1e-13
    return {
        "cutoff": cutoff,
        "new_leg_signed_contributions": contributions,
        "vacuum_ground_linear_amplitude_abs": float(abs(g_one)),
        "vacuum_excited_linear_amplitude_abs": float(abs(e_one)),
        "vacuum_excited_quadratic_matrix_power": float(e_two),
        "predicted_matrix_power": float(prediction),
        "vacuum_joint_contrast_cubic_coefficient": float(abs(g_one * e_two)),
    }


def run():
    import argparse
    import hashlib
    import importlib.util
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cp12-model", type=Path, required=True)
    parser.add_argument("--cutoff", type=int, required=True)
    parser.add_argument("--order", type=int, default=480)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--mechanism-only", action="store_true")
    args = parser.parse_args()
    source = args.cp12_model.read_bytes()
    git_blob = hashlib.sha1(f"blob {len(source)}".encode() + bytes([0]) + source).hexdigest()
    if git_blob != "c41b5d28485a2b962ccfa2c989ba3fccceb4918e":
        raise ValueError("The run requires model.py at pinned CP-12 revision 7be83fc")
    global cp12
    spec = importlib.util.spec_from_file_location("native_cp12", args.cp12_model)
    cp12 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cp12)
    output = short_paths(args.cutoff) if args.mechanism_only else experiment(args.cutoff, args.order)
    output["protocol_sha256"] = hashlib.sha256(Path(__file__).with_name("PROTOCOL.md").read_bytes()).hexdigest()
    output["followup_sha256"] = hashlib.sha256(Path(__file__).with_name("FOLLOWUP.md").read_bytes()).hexdigest()
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    print(f"Wrote {args.output}", flush=True)


if __name__ == "__main__":
    run()
