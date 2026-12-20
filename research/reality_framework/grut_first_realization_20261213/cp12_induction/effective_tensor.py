"""Independent electric and magnetic cell problems and a physical wave gate."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import LinearOperator, cg

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "metric_one_form"))
from metric_one_form import Cubes, seam


IDENTITY = np.eye(3)
DIRECTIONS = {
    "x": np.array([1., 0., 0.]),
    "oblique_normal": np.array([1., 1., 0.]) / math.sqrt(2),
    "in_plane_tangent": np.array([1., -1., 0.]) / math.sqrt(2),
    "vertical": np.array([0., 0., 1.]),
}
ARMS = ("uniform", "matched_laminate", "same_speed_unmatched", "columnar_deletion", "staggered_deletion")


def layer(level, period):
    high = np.remainder(level, period) >= period / 2
    contrast = np.sqrt(2 + np.sqrt(3))
    return np.sqrt(4 / 3) * np.where(high, contrast, 1 / contrast)


def retained(level, height, axis, period, arm):
    if arm not in ("columnar_deletion", "staggered_deletion"):
        return np.ones_like(level, dtype=bool)
    phase = np.remainder(level, period)
    slit = ((axis == 1) & (phase >= period / 2) & (phase < 3 * period / 4)) | (
        (axis == 0) & (phase >= 3 * period / 4)
    )
    if arm == "staggered_deletion":
        slit &= np.remainder(height, 2) == 1
    return ~slit


def epsilon_edge(level, height, axis, period, arm):
    if arm in ("matched_laminate", "same_speed_unmatched"):
        value = layer(level + np.where(axis < 2, .5, 0), period)
        return value if arm == "matched_laminate" else value**2
    return retained(level, height, axis, period, arm).astype(float)


def cell_problem(incidence, imposed, weights, volume):
    weights = np.sqrt(weights[:, None])
    differential = weights * incidence
    imposed = weights * imposed
    corrector = np.linalg.lstsq(differential, -imposed, rcond=1e-12)[0]
    residual = imposed + differential @ corrector
    stationarity = np.max(np.abs(differential.T @ residual))
    return residual.T @ residual / volume, float(stationarity)


def wave_spectrum(electric, magnetic):
    """Positive-form Maxwell symbol with electric and magnetic flux variables."""
    values, vectors = np.linalg.eigh(electric)
    assert min(values) > 0
    eps_half = (vectors * np.sqrt(values)) @ vectors.T
    electric_inverse_half = (vectors * (values**-0.5)) @ vectors.T
    whitened = eps_half @ magnetic @ eps_half
    ratio, axes = np.linalg.eigh(whitened)
    assert ratio[0] > -1e-11
    eigenvalue_ratio = None if ratio[0] <= 1e-10 else float(ratio[-1] / ratio[0])
    circle = electric_inverse_half @ axes[:, 1]
    circle /= np.linalg.norm(circle)

    def at(k):
        kx, ky, kz = k
        curl = np.array([[0., -kz, ky], [kz, 0., -kx], [-ky, kx, 0.]])
        kernel = electric_inverse_half @ curl.T @ magnetic @ curl @ electric_inverse_half
        eigenvalues = np.linalg.eigvalsh(kernel)
        assert eigenvalues[0] > -1e-11 and abs(eigenvalues[0]) < 1e-10
        physical = np.maximum(eigenvalues[1:], 0)
        return {
            "squared_speed": physical.tolist(),
            "relative_split": float(np.ptp(physical) / np.mean(physical)) if np.mean(physical) else 0.,
        }

    waves = {name: at(k) for name, k in DIRECTIONS.items()}
    waves["extreme_whitened_direction"] = at(circle)
    return {
        "inverse_electric": np.linalg.inv(electric).tolist(),
        "whitened_magnetic_eigenvalues": ratio.tolist(),
        "whitened_max_to_min_ratio": eigenvalue_ratio,
        "positive_common_metric": bool(eigenvalue_ratio is not None and abs(eigenvalue_ratio - 1) < 1e-9),
        "extreme_whitened_direction_chart": circle.tolist(),
        "wave_probes": waves,
    }


def periodic_cell(period, arm):
    # Translation along (1,-1,0) reduces a periodic cell to layer and height.
    z_period = 4 if arm == "staggered_deletion" else 1
    origins = np.indices((period, z_period)).reshape(2, -1).T
    volume = len(origins)
    steps = np.array([[1, 0], [1, 0], [0, 1]])
    dims = np.array([period, z_period])
    edge_id = np.full((period, z_period, 3), -1, dtype=int)
    edges = []
    eps = []
    for u, z in origins:
        for r in range(3):
            w = float(epsilon_edge(u, z, r, period, arm))
            if w:
                edge_id[u, z, r] = len(edges)
                edges.append((u, z, r))
                eps.append(w)
    incidence0 = np.zeros((len(edges), volume), dtype=np.int8)
    delta0 = np.zeros((len(edges), 3))
    for e, (u, z, r) in enumerate(edges):
        finish = (np.array([u, z]) + steps[r]) % dims
        incidence0[e, u*z_period + z] -= 1
        incidence0[e, finish[0]*z_period + finish[1]] += 1
        delta0[e, r] = 1.

    boundaries = []
    dual_marks = []
    mu_inverse = []
    for u, z in origins:
        origin = np.array([u, z])
        for r in range(3):
            s, t = (r+1) % 3, (r+2) % 3
            ahead_s = (origin + steps[s]) % dims
            ahead_t = (origin + steps[t]) % dims
            face = (
                edge_id[u, z, s], edge_id[*ahead_s, t],
                edge_id[*ahead_t, s], edge_id[u, z, t],
            )
            if min(face) < 0:
                continue
            boundary = np.zeros(len(edges), dtype=np.int8)
            np.add.at(boundary, list(face), [1, 1, -1, -1])
            boundaries.append(boundary)
            dual_marks.append(IDENTITY[r])
            local = layer(u + (steps[s, 0] + steps[t, 0]) / 2, period)
            mu_inverse.append(1 / local if arm == "matched_laminate" else 1.)
    incidence1 = np.asarray(boundaries)
    assert np.count_nonzero(incidence1 @ incidence0) == 0

    electric, electric_residual = cell_problem(incidence0, delta0, np.array(eps), volume)
    magnetic, magnetic_residual = cell_problem(incidence1, np.array(dual_marks), np.array(mu_inverse), volume)
    result = {
        "period": period, "layers_in_z": z_period, "arm": arm,
        "edge_and_face_counts_in_reduced_cell": [len(edges), len(boundaries)],
        "electric_permittivity": electric.tolist(),
        "magnetic_inverse_permeability": magnetic.tolist(),
        "stationarity_residuals": [electric_residual, magnetic_residual],
        **wave_spectrum(electric, magnetic),
    }
    if arm == "matched_laminate":
        medium = electric / np.linalg.det(electric)
        expected = np.array([[.625,-.125,0.],[-.125,.625,0.],[0.,0.,.75]])
        assert np.max(np.abs(medium - expected)) < 1e-11
        assert result["positive_common_metric"]
        result["common_optical_inverse_metric"] = medium.tolist()
    if arm == "same_speed_unmatched":
        assert not result["positive_common_metric"]
    return result


def grown_electric_case(c, period, arm):
    m = c.mesh
    coverage = np.bincount(c.edge_samples.ravel(), minlength=len(m.i)) / 8
    inner = np.bincount(c.corners.ravel(), minlength=m.n) == 8
    left = m.x[m.i] / m.h
    layer_index = np.rint(left[:, 0] + left[:, 1]).astype(int)
    height = np.rint(left[:, 2]).astype(int)
    epsilon = coverage * epsilon_edge(layer_index, height, c.edge_axis, period, arm)
    imposed = IDENTITY[c.edge_axis]
    gradient = c.d0[:, inner]
    normal = gradient.T @ gradient.multiply(epsilon[:, None])
    normal = normal.tocsr()
    preconditioner = diags(1 / normal.diagonal())
    source = -(gradient.T @ (epsilon[:, None] * imposed))
    response = imposed.copy()
    residual = []
    for i in range(3):
        answer, flag = cg(normal, source[:, i], rtol=2e-11, maxiter=1200, M=preconditioner)
        assert flag == 0
        response[:, i] += gradient @ answer
        residual.append(float(np.linalg.norm(gradient.T @ (epsilon * response[:, i]))))
    tensor = response.T @ (epsilon[:, None] * response) / c.corners.shape[1]
    return {
        "arm": arm, "period_in_link_spacings": period,
        "active_weighted_links": int(np.count_nonzero(epsilon)),
        "free_vertices": int(np.count_nonzero(inner)),
        "electric_permittivity": tensor.tolist(),
        "max_corrector_stationarity_residual": max(residual),
    }


def run():
    cases = [periodic_cell(period, arm) for period in (8, 32) for arm in ARMS]
    path = HERE.parent / "metric_one_form" / "results.json"
    pinned = json.loads(path.read_text())["runs"][-1]["growth"]
    mesh = seam.grow(pinned["n"])
    assert mesh.growth == pinned
    complex_ = Cubes.formed(mesh)
    grown = [grown_electric_case(complex_, period, arm) for arm, period in (
        ("uniform", 4), ("matched_laminate", 4), ("matched_laminate", 8),
        ("columnar_deletion", 4), ("staggered_deletion", 4),
    )]
    return {"periodic_cells": cases, "grown_electric_cases": grown, "growth": mesh.growth}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2) + "\n")


if __name__ == "__main__":
    main()
