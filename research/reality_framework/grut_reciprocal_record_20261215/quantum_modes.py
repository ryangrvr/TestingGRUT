"""Independent oscillator projection of the quantized live-record polarization law."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import eigsh

from replay import FluxCell, analytic


CASES = (
    (0.4, 1., np.pi/2),
    (1., 1., np.pi/2),
    (2., 1., np.pi/2),
    (1., 1., np.pi/4),
    (1., 1/np.sqrt(3), np.pi/2),
)
CUTOFFS = (12, 20, 32)


def quadratures(n, w):
    annihilator = diags(np.sqrt(np.arange(1,n)), 1, shape=(n,n), format="csr")
    x = (annihilator+annihilator.T)/np.sqrt(2*w)
    p = -1j*np.sqrt(w/2)*(annihilator-annihilator.T)
    return x, p


def oscillator_blocks(k, field, theta, n):
    u = 1/np.sqrt(1+field**2)
    mode = np.sqrt(k**2+1/u)
    coupling = np.sqrt(u)*field*np.sin(theta)
    x, p = quadratures(n, k)
    y, _ = quadratures(n, mode)
    vac = diags(
        (k*(np.arange(n)[:,None]+.5)+mode*(np.arange(n)[None,:]+.5)).ravel(), format="csr"
    )
    space = vac + k*coupling*kron(x,y,format="csr")
    time = vac - coupling*kron(p,y,format="csr")
    quarter = diags(np.repeat(np.exp(-.5j*np.pi*np.arange(n)), n), format="csr")
    defect = quarter@space@quarter.conj().T-time
    error = float(np.max(np.abs(defect.data), initial=0.))
    assert error < 1e-12
    return (space, time), kron(x,eye(n,format="csr"),format="csr"), error


def score(operator, projector, n):
    start = np.cos(.33*np.arange(n*n))
    values, cells = eigsh(operator,k=18,which="SA",v0=start,tol=4e-13)
    order = np.argsort(values)
    values,cells = values[order],cells[:,order]
    gaps = np.real(values[1:]-values[0])
    overlap = cells[:,1:].conj().T @ (projector @ cells[:,0])
    weights = 2*gaps*np.abs(overlap)**2
    bands = []
    for gap, weight in zip(gaps,weights):
        if bands and abs(gap-bands[-1][0]) < 1e-8:
            bands[-1][1] += weight
        else:
            bands.append([gap,weight])
    main = sorted(sorted(bands,key=lambda x:x[1])[-2:], key=lambda x:x[0])
    probability = np.abs(cells[:,0].reshape(n,n))**2
    boundary = probability[-1].sum()+probability[:,-1].sum()-probability[-1,-1]
    return {
        "ground_energy": float(np.real(values[0])),
        "main_gaps": [float(x[0]) for x in main],
        "main_weights": [float(x[1]) for x in main],
        "total_scored_weight": float(np.sum(weights)),
        "probability_at_cutoff_edge": float(boundary),
    }


def case(k, field, theta):
    classical = FluxCell(k, theta, field=field)
    poles, weights, _ = analytic(classical)
    rows = []
    for n in CUTOFFS:
        blocks, x, identity_error = oscillator_blocks(k,field,theta,n)
        observed = [score(h,x,n) for h in blocks]
        frequency_error = np.max(np.abs(np.array([r["main_gaps"] for r in observed]) - np.sqrt(poles)))
        weight_error = np.max(np.abs(np.array([r["main_weights"] for r in observed]) - weights))
        rows.append({
            "basis_per_oscillator": n, "polarizations": observed,
            "quarter_rotation_matrix_defect": identity_error,
            "largest_gap_error": float(frequency_error), "largest_weight_error": float(weight_error),
        })
    assert max(rows[-1]["largest_gap_error"], rows[-1]["largest_weight_error"]) < 1e-9
    return {"wavenumber": k, "field": field, "angle": theta, "cutoffs": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps({"quantum_replays":[case(*row) for row in CASES]},indent=2)+"\n")


if __name__ == "__main__":
    main()
