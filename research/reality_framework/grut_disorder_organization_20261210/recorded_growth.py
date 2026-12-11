"""Exact shape probabilities for coherent graph growth with transported records."""

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from unitary_growth import reduced_model


ROOT = Path(__file__).resolve().parent
STEP = 0.25
TICKS = 1024
MODES = TICKS + 1


def extension_amplitudes(shapes, generator, masks, source, step):
    mask = masks[source]
    extensions = [index for index, other in enumerate(masks) if (other & mask) == mask]
    restricted = generator[extensions][:, extensions]
    initial = np.zeros(len(extensions))
    initial[extensions.index(source)] = 1
    amplitudes = expm_multiply(-1j * step * restricted, initial, traceA=0.0)
    return extensions, amplitudes


def transition_operator(n, step):
    shapes, sizes, generator, _ = reduced_model(n)
    palette = {cell: index for index, cell in enumerate(sorted({cell for shape in shapes for cell in shape}))}
    masks = [sum(1 << palette[cell] for cell in shape) for shape in shapes]
    rows, columns, values = [], [], []
    for source, size in enumerate(sizes):
        if size == n:
            rows.append(source)
            columns.append(source)
            values.append(1.0)
            continue
        targets, amplitudes = extension_amplitudes(shapes, generator, masks, source, step)
        rows.extend([source] * len(targets))
        columns.extend(targets)
        values.extend(abs(amplitudes)**2)
    transition = coo_matrix(
        (values, (rows, columns)), shape=(len(shapes), len(shapes))
    ).tocsr()
    error = float(np.max(abs(np.asarray(transition.sum(axis=1)).ravel() - 1)))
    return shapes, sizes, generator, masks, transition, error


def verify_ages():
    shapes, sizes, operator, masks, transition, _ = transition_operator(4, STEP)
    states = {(0, ()): 1.0 + 0j}
    ordinary = np.eye(len(shapes))[:, 0]
    largest_probability_error = largest_norm_error = 0.0
    for _ in range(3):
        new_states = {}
        for (source, ages), amplitude in states.items():
            targets, propagation = extension_amplitudes(shapes, operator, masks, source, STEP)
            old = set(shapes[source])
            aged = [(cell, age + 1) for cell, age in ages]
            for target, factor in zip(targets, propagation, strict=True):
                newborn = [(cell, 1) for cell in shapes[target] if cell not in old]
                key = (target, tuple(sorted((*aged, *newborn))))
                # A present graph and its ages specify the earlier graph.
                if key in new_states:
                    raise ValueError("Distinct recorded histories interfered")
                new_states[key] = amplitude * factor
        states = new_states
        ordinary = transition.T @ ordinary
        recovered = np.zeros(len(shapes))
        for (index, _), amplitude in states.items():
            recovered[index] += abs(amplitude)**2
        largest_probability_error = max(largest_probability_error, float(np.max(abs(recovered - ordinary))))
        largest_norm_error = max(largest_norm_error, abs(float(recovered.sum()) - 1))
    return {
        "n": 4,
        "steps": 3,
        "maximum_shape_probability_discrepancy": largest_probability_error,
        "maximum_norm_error": largest_norm_error,
        "final_recorded_states": len(states),
    }


def replay(n):
    shapes, sizes, _, _, transition, stochastic_error = transition_operator(n, STEP)
    probability = np.eye(len(shapes))[:, 0]
    full = [0.0]
    expected = [1 / n]
    max_norm_error, max_decrease = 0.0, 0.0
    for _ in range(TICKS):
        probability = transition.T @ probability
        max_norm_error = max(max_norm_error, abs(float(probability.sum()) - 1))
        value = float(probability[sizes == n].sum())
        max_decrease = max(max_decrease, full[-1] - value)
        full.append(value)
        expected.append(float(probability @ sizes / n))
    return {
        "n": n,
        "shape_dimension": len(shapes),
        "record_modes_per_material_record": MODES,
        "graph_step_duration": STEP,
        "maximum_row_normalization_error": stochastic_error,
        "maximum_evolution_normalization_error": max_norm_error,
        "largest_decrease_in_full_stock_probability": max_decrease,
        "full_stock_probability_at_512": full[512],
        "minimum_full_stock_probability_512_to_1024": min(full[512:]),
        "full_stock_probability_at_1024": full[-1],
        "formation_gate": full[512] >= 0.9,
        "retention_gate": min(full[512:]) >= 0.9,
        "sampled_curves": [{
            "tick": tick, "full_stock_probability": full[tick],
            "mean_active_fraction": expected[tick],
        } for tick in (0, 32, 64, 128, 256, 512, 768, 1024)],
    }


def run():
    return {
        "protocol_sha256": hashlib.sha256((ROOT / "RECORD_PROTOCOL.md").read_bytes()).hexdigest(),
        "age_resolved_coherent_replay": verify_ages(),
        "cases": [replay(n) for n in (8, 12)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(result, encoding="utf-8")
    else:
        print(result, end="")
