"""Coherent branching with many parents and no arrival-rank register."""

import argparse
import json
from math import pi, prod, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.stats import binom

from assembly import TOLERANCE, evolve, growth_weight, real_symmetric


def empty_ports(tree):
    return sorted({site + (port,) for site in tree for port in (0, 1)} - tree)


def hook_probability(tree):
    sizes = [sum(other[:len(site)] == site for other in tree) for site in tree]
    return 1 / prod(sizes)


def occupation_layers(maximum):
    layers = [{frozenset({()}): 1.}]
    moves = []
    for size in range(1, maximum):
        current = layers[-1]
        next_layer = {}
        edges = []
        for parent, weight in current.items():
            ports = empty_ports(parent)
            assert len(ports) == size + 1
            for leaf in ports:
                daughter = parent | {leaf}
                flow = weight / len(ports)
                next_layer[daughter] = next_layer.get(daughter, 0.) + flow
                edges.append((daughter, parent, flow))
        layers.append(next_layer)
        moves.append(edges)
    return layers, moves


def all_layers(maximum):
    layers, edges = occupation_layers(maximum)
    rows = []
    blocks = []
    for layer, transitions in enumerate(edges, start=1):
        parents = layers[layer-1]
        daughters = layers[layer]
        p_index = {tree: i for i, tree in enumerate(parents)}
        d_index = {tree: i for i, tree in enumerate(daughters)}
        p = np.sqrt(list(parents.values()))
        d = np.sqrt(list(daughters.values()))
        coordinates = ([d_index[child] for child, _, _ in transitions],
                       [p_index[parent] for _, parent, _ in transitions])
        amplitudes = [flow / sqrt(parents[parent] * daughters[child])
                      for child, parent, flow in transitions]
        balanced = coo_matrix((amplitudes, coordinates), shape=(len(d), len(p))).tocsr()
        unweighted = coo_matrix((np.full(len(amplitudes), 1/sqrt(layer+1)), coordinates),
                                shape=balanced.shape).tocsr()
        forward_error = float(np.linalg.norm(balanced @ p - d))
        backward_error = float(np.linalg.norm(balanced.T @ d - p))
        hook_error = max(abs(weight - hook_probability(tree)) for tree, weight in daughters.items())
        assert max(forward_error, backward_error, hook_error) < TOLERANCE
        rows.append({"vertices": layer+1, "shapes": len(d),
                     "forward_residual": forward_error, "backward_residual": backward_error,
                     "hook_probability_error": hook_error,
                     "unweighted_forward_residual": float(np.linalg.norm(unweighted @ p-d)),
                     "unweighted_backward_residual": float(np.linalg.norm(unweighted.T @ d-p))})
        blocks.append((balanced, unweighted))
    return layers, blocks, rows


def propagate(radius, layers, blocks, control):
    sizes = [len(layer) for layer in layers[:radius+1]]
    offsets = np.r_[0, np.cumsum(sizes)]
    rows, cols, data = [], [], []
    for k, pair in enumerate(blocks[:radius]):
        block = pair[control].tocoo()
        rows.extend(offsets[k+1] + block.row)
        cols.extend(offsets[k] + block.col)
        data.extend(growth_weight(radius, k)*block.data)
    h = real_symmetric(offsets[-1], rows, cols, data)
    probabilities = np.concatenate([list(layer.values()) for layer in layers[:radius+1]])
    chart = []
    for theta in (pi/3, pi/2):
        expected_stages = binom.pmf(np.arange(radius+1), radius, sin(theta)**2)
        predicted = np.repeat(expected_stages, sizes)*probabilities
        observed = np.abs(evolve(h, 0, radius*theta))**2
        measured_stages = np.add.reduceat(observed, offsets[:-1])
        worst = float(np.max(np.abs(observed-predicted)))
        stage_error = float(np.max(np.abs(measured_stages-expected_stages)))
        if control == 0:
            assert max(worst, stage_error) < TOLERANCE
        chart.append({"t_over_R": theta, "largest_shape_probability_error": worst,
                      "largest_layer_probability_error": stage_error,
                      "full_occupation_probability": float(measured_stages[-1])})
    return {"R": radius, "total_configurations": int(offsets[-1]), "samples": chart}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    layers, blocks, identities = all_layers(8)
    data = {"layer_identities": identities,
            "balanced": [propagate(r, layers, blocks, 0) for r in (4, 6, 7)],
            "constant_weight_control": [propagate(r, layers, blocks, 1) for r in (4, 6, 7)]}
    args.output.write_text(json.dumps(data, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    main()
