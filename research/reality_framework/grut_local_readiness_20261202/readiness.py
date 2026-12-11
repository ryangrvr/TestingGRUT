"""Acquire a receipt from a local bond-stock transition under a stationary law."""

import argparse
import json
from math import ceil, log, sqrt
from pathlib import Path
import sys
from typing import NamedTuple

import numpy as np
from scipy.sparse import block_diag, coo_matrix, eye

REFERENCE = Path(__file__).resolve().parent.parent / (
    "grut_stationary_assembly_renewal_20261202"
)
sys.path.insert(0, str(REFERENCE))
from assembly import amplitude_bound, evolve, real_symmetric, TOLERANCE
from coordination import operator, path_weights, RADII, SCHEDULE
from physical_oracle import (
    allowed_forward as reference_continuation,
    energy as reference_energy,
    first_graphs,
    free_sites,
    shifted_graph,
    transform as reference_transform,
)
from renewal import history_position, parse_physical_bits


class State(NamedTuple):
    picture: tuple
    active: int
    parked: int


def seed(total, parked=0):
    return State(("seed",), total - parked, parked)


def labelled_children(size, picture):
    if picture[0] == "seed":
        return list(first_graphs(size))
    root, cap, tail = picture[1]
    return [
        (root, cap, tail + (vertex,))
        for vertex in sorted(free_sites(size, picture[1]))
    ]


def orbit_children(capacity, picture):
    length = 0 if picture[0] == "seed" else picture[1]
    return [length + 1] if length < capacity else []


def orbit_continuation(picture):
    phase, length, position = picture
    if phase == "return":
        yield ("return", length, position - 1) if position else ("repair", length, 0), 1.
    elif phase == "repair":
        yield ("repair", length, position + 1) if position < 4 else ("send", length, 1), 1.
    elif position < length:
        yield ("send", length, position + 1), 1.


def transitions(state, children, extent, continuation, *, exchange, audit, cut_return):
    picture, active, parked = state
    phase = picture[0]
    if phase in ("seed", "growth"):
        if exchange and parked:
            yield State(picture, active + 1, 0), exchange
        elif exchange and active:
            yield State(picture, active - 1, 1), exchange

        if active:
            # The receipt rule accesses only the mobile depot occupations.
            receipt = active == 1 and (parked == 0 or not audit)
            next_phase = "receipt" if receipt else "growth"
            daughters = children(picture)
            for daughter in daughters:
                target = State((next_phase, daughter), active - 1, parked)
                yield target, 1 / sqrt(len(daughters))
        return

    if phase == "receipt":
        graph = picture[1]
        yield State(("return", graph, extent(graph)), active, parked), 1.
        return

    if cut_return and phase == "return" and picture[2] == 1:
        return
    for target, strength in continuation(picture):
        yield State(target, active, parked), strength


def assemble(starts, children, extent, continuation, *, exchange=0., audit=True, cut_return=False):
    """List reachable states and add the reverses of all nonzero matrix elements."""
    states = list(starts)
    labels = {state: i for i, state in enumerate(states)}
    edges = {}
    for i, state in enumerate(states):
        for target, strength in transitions(
            state, children, extent, continuation, exchange=exchange,
            audit=audit, cut_return=cut_return,
        ):
            if target not in labels:
                labels[target] = len(states)
                states.append(target)
            j = labels[target]
            edge = min(i, j), max(i, j)
            assert edges.setdefault(edge, strength) == strength
    rows = np.fromiter((i for i, _ in edges), dtype=int)
    cols = np.fromiter((j for _, j in edges), dtype=int)
    weights = np.fromiter(edges.values(), dtype=float)
    stock = np.array([
        state.active + state.parked
        + (0 if state.picture[0] == "seed" else extent(state.picture[1]))
        for state in states
    ])
    assert np.array_equal(stock[rows], stock[cols])
    h = real_symmetric(len(states), rows, cols, weights)
    return states, labels, h


def orbit_model(capacity, starts, **options):
    return assemble(
        starts, lambda picture: orbit_children(capacity, picture),
        int, orbit_continuation, **options,
    )


def to_orbit(state):
    picture = state.picture
    phase = picture[0]
    if phase == "seed":
        return state
    length = len(picture[1][2])
    if phase in ("growth", "receipt"):
        projected = (phase, length)
    elif phase == "repair":
        _, syndrome = parse_physical_bits(picture[2])
        projected = (phase, length, history_position(picture[3], syndrome))
    elif phase == "send":
        projected = (phase, length, picture[3])
    else:
        projected = (phase, length, picture[2])
    return State(projected, state.active, state.parked)


def relabel(state, permutation):
    if state.picture[0] == "receipt":
        picture = ("receipt", shifted_graph(state.picture[1], permutation))
    else:
        picture = reference_transform(state.picture, permutation)
    return state._replace(picture=picture)


def labelled_trial(capacity, total, parked, exchange, history):
    size = capacity + 3
    start = seed(total, parked)
    extent = lambda graph: len(graph[2])
    states, labels, h = assemble(
        [start], lambda picture: labelled_children(size, picture), extent,
        lambda picture: reference_continuation(size, history, picture),
        exchange=exchange,
    )
    reduced, indices, h_r = orbit_model(capacity, [start], exchange=exchange)
    columns = np.array([indices[to_orbit(state)] for state in states])
    counts = np.bincount(columns, minlength=len(reduced))
    assert np.all(counts > 0)
    lift = coo_matrix(
        (1. / np.sqrt(counts[columns]), (np.arange(len(states)), columns)),
        shape=(len(states), len(reduced)),
    ).tocsr()
    intertwining = float(np.max(np.abs((h @ lift - lift @ h_r).data), initial=0.))
    assert intertwining < TOLERANCE

    permutation = list(range(size))
    permutation[0], permutation[-1] = permutation[-1], permutation[0]
    relabelled = np.array([labels[relabel(state, permutation)] for state in states])
    assert (h[relabelled, :][:, relabelled] - h).nnz == 0
    assert all(reference_energy(state.picture) == 4 for state in states)
    assert all(state.picture[-1] == history for state in states if state.picture[0] == "send")

    time = 1.30 * total
    observed = evolve(h, 0, time)
    expected = lift @ evolve(h_r, 0, time)
    error = float(np.linalg.norm(observed - expected))
    assert error < TOLERANCE
    ready_extents = sorted({
        len(state.picture[1][2]) for state in states if state.picture[0] == "receipt"
    })
    assert ready_extents == ([] if parked and not exchange else [total])
    return {
        "eligible_extent": capacity, "starting_stock": total, "starting_parked": parked,
        "exchange_rate": exchange, "history": history, "labelled_states": len(states),
        "reduced_states": len(reduced), "receipt_extents": ready_extents,
        "intertwining_max_residual": intertwining, "propagation_norm_residual": error,
        "wrong_history_support": False,
    }


def effect_masks(states, readout):
    receipt, activated, delivered, false_receipt = [], [], [], []
    for state in states:
        phase = state.picture[0]
        has_receipt = phase not in ("seed", "growth")
        at_cap = phase in ("repair", "send") or (phase == "return" and state.picture[2] == 0)
        received = phase == "send" and state.picture[2] >= readout
        receipt.append(has_receipt)
        activated.append(at_cap)
        delivered.append(received)
        false_receipt.append(has_receipt and (state.active + state.parked > 0))
    return {name: np.array(mask, dtype=bool) for name, mask in (
        ("receipt_outstanding_or_used", receipt), ("cap_activation", activated),
        ("delivery", delivered), ("premature_receipt", false_receipt),
    )}


def observe(h, initial, time, masks):
    p = np.abs(evolve(h, initial, time))**2
    assert abs(p.sum() - 1.) < TOLERANCE
    return {key: float(p[mask].sum()) for key, mask in masks.items()}


def ideal_window(archive):
    rows = []
    for radius in RADII:
        states, _, h = orbit_model(radius, [seed(radius)])
        prior = operator(path_weights(radius))
        assert h.shape == prior.shape and (h - prior).nnz == 0
        terminal = State(("receipt", radius), 0, 0)
        previous = (State(("growth", radius - 1), 1, 0) if radius > 1 else seed(radius))
        assert states[radius] == terminal and states[radius - 1] == previous
        assert h[radius, radius - 1] == h[radius - 1, radius] == 1.
        effects = effect_masks(states, ceil(radius / 10))
        assert not effects["premature_receipt"].any()
        samples = []
        for c, record in zip(SCHEDULE, archive[radius], strict=True):
            assert c == record["t_over_R"]
            pop = observe(h, 0, c * radius, effects)
            error = abs(pop["delivery"] - record["raw_delivered_contrast"])
            assert error < TOLERANCE
            assert radius < 128 or pop["delivery"] >= 0.55
            samples.append({"t_over_R": c, **pop, "archive_difference": error})
        rows.append({"R": radius, "states": len(states), "old_chain_exact": True,
                     "inverse_terminal_move": True, "samples": samples})
    return rows


def stress_arm(radius, capacity, total, parked, **options):
    states, _, h = orbit_model(capacity, [seed(total, parked)], **options)
    masks = effect_masks(states, ceil(radius / 10))
    return {
        "support": {name: bool(mask.any()) for name, mask in masks.items()},
        "samples": [
            {"t_over_R": c, **observe(h, 0, c * radius, masks)}
            for c in (1.30, 2.60)
        ],
    }


def stress_tests(radius):
    arms = {
        "parked": stress_arm(radius, radius, radius, 1),
        "delayed": stress_arm(radius, radius, radius, 1, exchange=0.125),
        "obstructed_growth": stress_arm(radius, radius - 1, radius, 0),
        "cut_return": stress_arm(radius, radius, radius, 0, cut_return=True),
        "empty": stress_arm(radius, radius, 0, 0),
        "faulty_active_only": stress_arm(radius, radius, radius, 1, audit=False),
    }
    for name in ("parked", "obstructed_growth", "empty"):
        assert not any(arms[name]["support"].values())
    cut = arms["cut_return"]["support"]
    assert cut["receipt_outstanding_or_used"] and not (cut["cap_activation"] or cut["delivery"])
    good = arms["delayed"]["support"]
    assert good["delivery"] and not good["premature_receipt"]
    bad = arms["faulty_active_only"]["support"]
    assert bad["delivery"] and bad["premature_receipt"]

    # A factor with no interaction has the same reduced motion for any of its states.
    visible_states, _, visible_h = orbit_model(radius, [seed(radius - 1)])
    dimension = len(visible_states)
    enlarged_h = block_diag((visible_h, visible_h + eye(dimension)), format="csr")
    visible_effects = effect_masks(visible_states, ceil(radius / 10))
    enlarged_effects = {key: np.tile(mask, 2) for key, mask in visible_effects.items()}
    time = 1.30 * radius
    outputs = observe(enlarged_h, 0, time, enlarged_effects)
    isolated = observe(enlarged_h, dimension, time, enlarged_effects)
    difference = max(abs(outputs[key] - isolated[key]) for key in outputs)
    assert difference < TOLERANCE
    arms["isolated_extra_stock"] = {
        "accounted_stock": radius - 1, "extra_isolated_stock": 1,
        "cap_activation_matches_visible_exactly": True, "visible_outputs": outputs,
        "observed_replay_difference": difference,
        "false_against_enlarged_inventory": isolated["cap_activation"],
    }
    return arms


def paired_activation(radius):
    starts = [seed(radius), seed(radius, 1)]
    states, labels, h = orbit_model(radius, starts)
    completed = State(("receipt", radius), 0, 0)
    stalled = State(("growth", radius - 1), 0, 1)
    masks = effect_masks(states, ceil(radius / 10))
    assert not masks["cap_activation"][labels[completed]]
    assert not masks["cap_activation"][labels[stalled]]
    tape_reach = labels[stalled]
    stalled_pop = np.zeros(len(states), dtype=bool)
    seen, queue = {tape_reach}, [tape_reach]
    for column in queue:
        stalled_pop[column] = True
        for neighbor in h.indices[h.indptr[column]:h.indptr[column + 1]]:
            if neighbor not in seen:
                seen.add(neighbor)
                queue.append(neighbor)
    assert not (masks["cap_activation"] & stalled_pop).any()

    samples = []
    for c in (0., 0.25, 0.5, 1., 1.3, 2.6):
        t = c * radius
        complete_pop = observe(h, labels[completed], t, masks)
        stalled_result = observe(h, labels[stalled], t, masks)
        contrast = complete_pop["cap_activation"] - stalled_result["cap_activation"]
        cap = 0. if t == 0. else amplitude_bound(radius + 1, t, (1.,))[0] ** 2
        assert stalled_result["cap_activation"] < TOLERANCE
        assert contrast <= cap + TOLERANCE
        samples.append({
            "t_over_R": c, "complete_activation": complete_pop["cap_activation"],
            "stalled_activation": stalled_result["cap_activation"],
            "local_activation_effect_contrast": contrast, "bound": cap,
        })
    return {"R": radius, "same_stationary_operator": True,
            "minimum_transition_order_to_cap": radius + 1, "samples": samples}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    reference = json.loads((REFERENCE / "COORDINATION_RESULTS.json").read_text())
    prior = {run["R"]: run["observations"] for run in reference["uniform"]}
    data = {
        "labelled": [
            labelled_trial(3, total, parked, exchange, history)
            for total, parked, exchange in (
                (1, 0, 0.), (2, 0, 0.), (3, 0, 0.), (3, 1, 0.), (3, 1, 0.125))
            for history in (0, 1)
        ],
        "ideal": ideal_window(prior),
        "controls": stress_tests(16),
        "paired_activation": paired_activation(16),
        "illustrative_5_percent_locality_time": 128 - log(2 / 0.90),
    }
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
