"""Read probe modes and graph registers supported entirely in the exterior."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from followup import changed_graph_operators
from pilot import Basis, ExteriorReceiver, HELD, Operators, PROBES, TOL, initial


def transform(coefficients, basis, outside, graph_receiver, graph_hidden, is_vacuum):
    """Build the amplitude matrix across the declared physical tensor split."""
    n = basis.n_graph
    width = len(outside) + 1
    graph_index = np.array([entry[0] for entry in basis.image.values()])
    graph_weight = np.sqrt(basis.graph_weights[graph_index])
    positions_inside = tuple(sorted(set(range(basis.n)) - set(outside)))
    inner_columns = 4 + len(positions_inside) + 1
    rows, cols, data = [], [], []
    block = graph_receiver * width
    for stage in range(4):
        rows.append(block)
        cols.append(graph_hidden * inner_columns + stage)
        slot = (stage * n + graph_index if is_vacuum or stage < 3 else
                3 * n + basis.held_slots[graph_index])
        data.append(coefficients[slot] / graph_weight)
    if not is_vacuum:
        for p in range(basis.n):
            slots = np.array([basis.indices(mask, p)[1] for mask in basis.image])
            if p in outside:
                receiver_index, environment_index = 1 + outside.index(p), inner_columns - 1
            else:
                receiver_index, environment_index = 0, 4 + positions_inside.index(p)
            rows.append(block + receiver_index)
            cols.append(graph_hidden * inner_columns + environment_index)
            data.append(coefficients[3 * n + slots] / np.sqrt(basis.probe_weights[slots]))
    amplitude = coo_matrix(
        (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
        shape=((int(graph_receiver.max()) + 1) * width,
               (int(graph_hidden.max()) + 1) * inner_columns),
    ).tocsr()
    density = (amplitude @ amplitude.conj().T).toarray()
    assert abs(np.trace(density) - 1) < TOL
    return density


def one_readout(operator, probe, arm, inside, vacuum=False):
    h = operator.hamiltonian(probe, arm, vacuum=vacuum)
    initial_state = initial(operator.basis, "two_cycles", h.shape[0], inside)
    generator = -4j * h
    return expm_multiply(generator, initial_state, traceA=generator.diagonal().sum())


def run():
    n, inside = 8, {0, 1, 2, 3}
    outside = tuple(i for i in range(n) if i not in inside)
    basis = Basis(n, 2, ((0,), (1, 2, 3), outside))
    operator = Operators(basis)
    unrestricted = ExteriorReceiver(operator, inside)
    g = operator.graph, operator.graph_probe
    g_slow = changed_graph_operators(basis, "slow_saturated")
    exterior_mask = sum(1 << i for i, (a, b) in enumerate(basis.edges)
                        if a in outside and b in outside)
    masks = np.array(list(basis.image))
    _, graph_receiver = np.unique(masks & exterior_mask, return_inverse=True)
    _, graph_hidden = np.unique(masks & ~exterior_mask, return_inverse=True)
    rows = {}
    cases = (("screened", "screened", g), ("contact_only", "contact_only", g),
             ("slow_saturated", "screened", g_slow), ("graph_cut", "graph_cut", g))
    for name, arm, graph_matrices in cases:
        operator.graph, operator.graph_probe = graph_matrices
        empty = one_readout(operator, None, arm, inside, vacuum=True)
        rho_empty = transform(empty, basis, outside, graph_receiver, graph_hidden, True)
        for probe in PROBES:
            active = one_readout(operator, probe, arm, inside)
            rho_active = transform(active, basis, outside, graph_receiver, graph_hidden, False)
            direct = np.abs(active[3 * basis.n_graph:][unrestricted.external]) ** 2
            arrival = float(direct.sum())
            receiver_arrival = float(rho_active.diagonal().real.reshape(-1, len(outside) + 1)[:, 1:].sum())
            assert abs(arrival - receiver_arrival) < TOL
            local_distance = float(np.abs(np.linalg.eigvalsh(rho_active - rho_empty)).sum() / 2)
            all_records = unrestricted.distance(active, empty, arrival)
            assert arrival - TOL <= local_distance <= all_records + TOL
            if name == "graph_cut":
                assert local_distance < TOL
            rows[f"{name}/{probe}"] = {
                "exterior_probe": arrival, "exterior_graph_and_probe": local_distance,
                "all_graph_and_exterior_probe": all_records,
            }
    return {"vertices": n, "time": 4., "runs": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    output = parser.parse_args().output
    data = run()
    data["spec_sha256"] = hashlib.sha256(Path(__file__).with_name("RECEIVER_SPEC.md").read_bytes()).hexdigest()
    output.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
