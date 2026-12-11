"""Frozen record law: exact monotone kernels and finite-resource moment bounds."""
import argparse
import hashlib
import json
import sys
from math import ceil, sqrt, log, sin
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

ROOT = Path(__file__).resolve().parent
PARENT = ROOT.parent / 'grut_disorder_organization_20261210'
sys.path.insert(0, str(PARENT))
from unitary_growth import reduced_model
from recorded_growth import transition_operator as parent_kernel

DELTA = .25
TICKS = 1024
N_CASES = (4, 6, 8, 10, 12, 14, 16)


def corner_bound(n):
    m = ceil(n ** (1 / 3))
    while m > 1 and (m-1)**3 >= n:
        m -= 1
    while m**3 < n:
        m += 1
    return m*m + 3 * ceil(n / m)


def extension_indices(source, successors):
    seen = {source}
    todo = [source]
    for s in todo:
        for t in successors[s]:
            if t not in seen:
                seen.add(t)
                todo.append(t)
    return np.asarray(sorted(seen), dtype=np.int32)


def compute_kernel(n, step=DELTA):
    shapes, sizes, generator, _ = reduced_model(n)
    successors = [
        [int(j) for j in generator.indices[generator.indptr[i]:generator.indptr[i+1]]
         if sizes[j] > sizes[i]]
        for i in range(len(shapes))
    ]
    rows, cols, values = [], [], []
    diagonal = np.ones(len(shapes))
    for i, k in enumerate(sizes):
        if k == n:
            rows.append(i); cols.append(i); values.append(1.)
            continue
        successors_i = successors[i]
        if not successors_i:
            raise ValueError("Nonterminal shape has no corner.")
        if k == n-1:
            # Exact one-newborn star; old vertices are protected.
            hazard = sin(step * sqrt(len(successors_i) / n))**2
            targets = [i] + successors_i
            probability = np.r_[1-hazard, np.full(len(successors_i), hazard/len(successors_i))]
        else:
            targets = extension_indices(i, successors)
            block = generator[targets][:, targets]
            start = np.zeros(len(targets))
            start[0] = 1.
            probability = abs(expm_multiply(-1j*step*block, start, traceA=0.))**2
        diagonal[i] = probability[0]
        rows.extend([i]*len(targets))
        cols.extend(targets)
        values.extend(probability)
    K = coo_matrix((values, (rows, cols)), shape=generator.shape).tocsr()
    err = float(np.max(abs(np.asarray(K.sum(axis=1)).ravel() - 1)))
    return shapes, sizes, generator, successors, K, diagonal, err


def verify_moments(n):
    shapes, sizes, H, successors, K, diagonals, error = compute_kernel(n)
    C = corner_bound(n)
    delta = sqrt(.4 / C)
    z = delta*delta*C
    max_count = 0
    worst4 = 0.
    worst6root = 0.
    worst_hazard_ratio = 0.
    worst_tv = 0.
    for i, k in enumerate(sizes):
        if k == n:
            continue
        targets = extension_indices(i, successors)
        Hs = H[targets][:, targets]
        source = np.eye(1, len(targets), 0).ravel()
        H1 = Hs @ source
        H2 = Hs @ H1
        H3 = Hs @ H2
        M2 = float(H1 @ H1)
        M4 = float(H2 @ H2)
        c = len(successors[i])
        max_count = max(max_count, c)
        assert abs(M2 - c*(n-k)/n) < 1e-12
        assert c >= 3 and c <= C
        assert M4 <= 3*C*M2 + 1e-12
        assert np.linalg.norm(H3) <= 6*C*sqrt(M2) + 1e-12
        prob = abs(expm_multiply(-1j*delta*Hs, source, traceA=0.))**2
        hazard = float(prob[1:].sum())
        ideal = abs(H1[1:])**2/M2
        tv = float(.5*abs(prob[1:]/hazard-ideal).sum())
        assert hazard >= delta**2*M2/4 - 1e-12
        assert tv <= 5*z + 1e-12
        worst_hazard_ratio = max(worst_hazard_ratio, delta**2*M2/(4*hazard))
        worst_tv = max(worst_tv, tv)
        worst4 = max(worst4, M4/(C*M2))
        worst6root = max(worst6root, float(np.linalg.norm(H3)/(C*sqrt(M2))))
    return {"n": n, "checked_nonterminal": int(sum(sizes<n)),
            "corner_bound": C, "max_addable": max_count,
            "maximum_M4_over_C_M2": worst4,
            "maximum_norm_H3_over_C_norm_H1": worst6root,
            "largest_lower_bound_over_hazard": worst_hazard_ratio,
            "max_TV_at_z_point4": worst_tv, "kernel_norm_error":error}


def first_tick(p, threshold):
    found = np.flatnonzero(p>=threshold)
    return int(found[0]) if len(found) else None


def replay(n):
    shapes, sizes, H, succ, K, diagonal, error = compute_kernel(n)
    KT = K.T.tocsr()
    p = np.zeros(len(shapes)); p[0] = 1
    terminal = sizes==n
    survival_index = int(np.argmax(np.where(terminal,-1,diagonal)))
    full = []
    missing = {}
    at_slow_size = {}
    norm_error = 0.
    for tick in range(TICKS+1):
        full.append(float(p[terminal].sum()))
        norm_error = max(norm_error, abs(float(p.sum())-1))
        if tick in (128,256,512,1024):
            missing[str(tick)] = float(p @ (n-sizes))
            at_slow_size[str(tick)] = float(p[sizes==sizes[survival_index]].sum())
        if tick != TICKS: p = KT @ p
    f = np.asarray(full)
    out = {
        "n":n, "shape_dimension":len(shapes), "kernel_nnz":int(K.nnz),
        "max_row_normalization_error":error,
        "max_evolution_norm_error":norm_error,
        "max_corners":max(map(len,succ)),
        "corner_upper_bound":corner_bound(n),
        "maximum_nonterminal_survival_eigenvalue":float(diagonal[survival_index]),
        "largest_survival_shape_size":int(sizes[survival_index]),
        "largest_survival_corner_count":len(succ[survival_index]),
        "one_left_three_corners_survival":1-sin(DELTA*sqrt(3/n))**2,
        "tail_rate_per_tick":float(-log(diagonal[survival_index])),
        "mean_missing_stock":missing, "mass_at_slowest_shape_size":at_slow_size,
        "infidelity_at_512":float(1-f[512]), "infidelity_at_1024":float(1-f[1024]),
        "first_ticks":{str(t):first_tick(f,t) for t in (.9,.99,.9999)},
        "formation_gate":bool(f[512]>=.9),
        "retention_gate":bool(f[512:].min()>=.9),
        "maximum_decrease":float(max(0., np.max(f[:-1]-f[1:]))),
        "full_stock_curve":full,
    }
    print(n, out["shape_dimension"], out["infidelity_at_512"], out["first_ticks"], flush=True, file=sys.stderr)
    return out


def run():
    comparisons = [replay(n) for n in N_CASES]
    prev = json.loads((PARENT/'record_results.json').read_text())
    errors = {}
    for reference in prev['cases']:
        n = reference['n']
        case = next(x for x in comparisons if x['n']==n)
        errors[str(n)] = max(
            abs(case['full_stock_curve'][row['tick']]-row['full_stock_probability'])
            for row in reference['sampled_curves']
        )
    _, _, _, _, K, _, _ = compute_kernel(6)
    _, _, _, _, oldK, _ = parent_kernel(6, DELTA)
    diff = K-oldK
    assert max(errors.values()) <= 1e-10
    return {
        "protocol_sha256":hashlib.sha256((ROOT/'PROTOCOL.md').read_bytes()).hexdigest(),
        "parameters":{"delta":DELTA,"record_modes":1025,"ticks":TICKS,"stock_sizes":N_CASES},
        "old_full_curve_max_checkpoint_errors":errors,
        "parent_full_kernel_check_n6":float(np.max(abs(diff.data),initial=0)),
        "moment_checks":[verify_moments(n) for n in range(2,9)],
        "cases":comparisons,
    }


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    text=json.dumps(run(),indent=2,allow_nan=False)+'\n'
    if args.output: args.output.write_text(text)
    else: print(text,end='')
