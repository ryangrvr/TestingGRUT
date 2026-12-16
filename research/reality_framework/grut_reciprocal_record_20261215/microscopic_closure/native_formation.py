"""A parity write powered by a formed link in the live native CP-12 basis."""

import argparse
from importlib.util import module_from_spec, spec_from_file_location
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.sparse import block_diag, coo_matrix, csr_matrix, eye, kron
from scipy.sparse.linalg import expm_multiply

from escape_completion import local_encoder


def live_carrier(native, sites, links, cutoff):
    graph, basis, labels, _ = native.build(sites, links, cutoff)
    edges = tuple(itertools.combinations(range(sites), 2))
    masks = np.array([state[0] for state in basis])
    present_at_root = np.zeros(len(basis), dtype=bool)
    rows, cols = [], []
    for edge, (i, j) in enumerate(edges):
        selected = np.flatnonzero(masks & (1 << edge))
        rows.extend((sites * selected + i, sites * selected + j))
        cols.extend((sites * selected + j, sites * selected + i))
        if i == 0:
            present_at_root[selected] = True
    initial_edges = ((1, 2), (1, 3), (2, 3), (3, 4))[:links]
    initial_mask = sum(1 << edges.index(edge) for edge in initial_edges)
    filled_bonds = ((1 << len(edges)) - 1) << sites
    source = labels[(initial_mask, filled_bonds, (0,) * (2 * len(edges)))]
    assert not present_at_root[source]
    dimension = sites * len(basis)
    hops = coo_matrix((np.full(sum(len(row) for row in rows), -native.HOP),
                       (np.concatenate(rows), np.concatenate(cols))),
                      shape=(dimension, dimension)).tocsr()
    generator = kron(graph, eye(sites, format="csr"), format="csr") + hops
    cutoff_support = np.array([max(map(abs, state[2])) == cutoff for state in basis])
    return graph, generator, source, present_at_root, cutoff_support


def samples(generator, start, times, step_count):
    normalized = -1j * generator
    trace = np.sum(normalized.diagonal())
    duration = times[1] - times[0]
    for j in range(0, len(times)-1, step_count):
        count = min(step_count, len(times)-1-j)
        waves = expm_multiply(normalized, start, start=0., stop=count * duration, num=count+1,
                              traceA=trace)
        yield from waves[:-1]
        start = waves[-1].copy()
    yield start


def dressed_check(generator, source, sites):
    encoder = csr_matrix(local_encoder())
    address = block_diag([eye(8, format="csr") if i % sites == 0 else encoder
                          for i in range(generator.shape[0])], format="csr")
    dressed = address @ kron(generator, eye(8, format="csr"), format="csr") @ address.T
    initial = np.zeros(dressed.shape[0])
    initial[8 * sites * source + np.array([4, 5])] = np.sqrt(.5)
    bare_initial = np.zeros(generator.shape[0])
    bare_initial[sites * source] = 1.
    result = []
    for time in (1., 4., 7., 12.):
        full = expm_multiply((-1j*time)*dressed, initial).reshape(-1, sites, 8)
        bare = expm_multiply((-1j*time)*generator, bare_initial).reshape(-1, sites)
        away = float(np.sum(abs(bare[:, 1:])**2))
        encoded = float(np.sum(abs(full[:, 1:, [1, 2]])**2))
        wrong = float(np.sum(abs(full[:, 1:, [0, 3, 4, 5, 6, 7]])**2))
        result.append([time, away, encoded, wrong])
    assert max(abs(row[1]-row[2]) for row in result) < 1e-13
    assert max(row[3] for row in result) < 1e-26
    return result


def run(native, sites, links, cutoff):
    graph, generator, source, root_links, cutoff_support = live_carrier(native, sites, links, cutoff)
    initial = np.zeros(generator.shape[0])
    initial[sites * source] = 1.
    graph_start = np.zeros(graph.shape[0])
    graph_start[source] = 1.

    first = (generator @ initial).reshape(-1, sites)
    assert np.max(abs(first[:, 1:])) == 0.
    second = (generator @ first.flatten()).reshape(-1, sites)
    measured = np.sum(second[:, 1:]**2) / 4
    edge_slots = sites * (sites - 1) // 2
    expected = links * (sites-1) * (native.HOP * native.GAMMA / edge_slots)**2 / 4
    assert abs(measured-expected) < 1e-14

    times = np.linspace(0., 24., 97)
    completed, activated, joint, cutoff_mass, norm_errors = [], [], [], [], []
    for wave in samples(generator, initial, times, 8):
        weights = abs(wave.reshape(-1, sites))**2
        emitted = weights[:, 1:].sum(axis=1)
        graph_weights = weights.sum(axis=1)
        completed.append(float(np.sum(emitted)))
        activated.append(float(np.sum(graph_weights[root_links])))
        joint.append(float(np.sum(emitted[root_links])))
        cutoff_mass.append(float(np.sum(graph_weights[cutoff_support])))
        norm_errors.append(float(abs(np.sum(graph_weights)-1)))
    assert max(norm_errors) < 1e-12

    control = []
    for wave in samples(graph, graph_start, times, 8):
        control.append(float(np.sum(abs(wave[root_links])**2)))
    return {
        "sites": sites, "links": links, "cutoff": cutoff, "physical_graph_states": graph.shape[0],
        "physical_graph_and_carrier_states": generator.shape[0],
        "exact_series_completion_t4_coefficient": float(measured),
        "predicted_two_interaction_coefficient": expected,
        "time": times.tolist(), "probability_complete": completed, "probability_root_link": activated,
        "joint_root_link_and_completion": joint, "native_alone_probability_root_link": control,
        "cutoff_population": cutoff_mass, "max_norm_error": max(norm_errors),
        "explicit_dressed_hamiltonian_check": dressed_check(generator, source, sites) if sites == 4 else None,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    spec = spec_from_file_location("pinned_native_cp12", args.native)
    native = module_from_spec(spec)
    spec.loader.exec_module(native)
    rows = []
    for sites, links, cutoff in ((4, 3, 1), *((5, 4, limit) for limit in (1, 2, 3, 4))):
        rows.append(run(native, sites, links, cutoff))
        args.output.write_text(json.dumps({"no_root_attachment_completion": 0., "live_graph": rows},
                                          indent=2) + "\n")
        print(sites, links, cutoff, max(rows[-1]["probability_complete"]), flush=True)


if __name__ == "__main__":
    main()
