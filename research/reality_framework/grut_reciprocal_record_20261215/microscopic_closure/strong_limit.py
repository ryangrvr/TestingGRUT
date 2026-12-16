"""Count the signed minimal CP-12 Wilson paths at large electric coefficient."""

import argparse
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
import itertools
import json
from math import comb, factorial
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import eigsh

from strong_electric import CUBE, SQUARE, Motif, loop


def directed_paths(native, cycle):
    length = len(cycle)
    vertices = max(cycle) + 1
    edges = tuple(itertools.combinations(range(vertices), 2))
    bonds = [edges.index(tuple(sorted((i, j)))) for i, j in zip(cycle, cycle[1:] + cycle[:1])]
    graph = sum(1 << j for j in bonds)
    initial_bits = ((1 << len(edges)) - 1) << vertices
    vertex_bits = (1 << vertices) - 1
    ops = []
    for index, (i, j) in enumerate(zip(cycle, cycle[1:] + cycle[:1])):
        site = vertices + bonds[index]
        sign = 1 if i < j else -1
        ops.append((i, site, sign, 0))
        readiness = (1 << (2*index)) | (1 << (2*((index+1) % length)))
        ops.append((site, j, -sign, readiness))

    full = (1 << len(ops)) - 1
    states = {0: (initial_bits, 1, 1)}
    for mask in range(full):
        if mask not in states:
            continue
        bits, count, signed = states[mask]
        if mask:
            assert bits & vertex_bits
        for index, (dest, src, incidence, prerequisite) in enumerate(ops):
            bit = 1 << index
            if mask & bit or (mask & prerequisite) != prerequisite:
                continue
            found = native.hop(bits, dest, src)
            assert found is not None
            new_bits, sign = found
            previous_bits, previous_count, previous_sign = states.get(mask | bit, (new_bits, 0, 0))
            assert new_bits == previous_bits
            states[mask | bit] = (new_bits, previous_count+count, previous_sign+sign*incidence*signed)
    bits, count, signed = states[full]
    assert bits == initial_bits
    assert signed == -count

    initial = (graph, initial_bits, (0,) * (2 * len(edges)))
    final = native.wilson_vector(vertices, cycle, initial)
    assert final is not None and not native.gauss(vertices, final).any()
    assert sum(map(abs, final[2])) == 2*length
    tangent = {1: 1}
    for m in range(2, 2*length, 2):
        tangent[m+1] = sum(comb(m, j)*tangent[j]*tangent[m-j] for j in range(1, m, 2))
    assert count == length*tangent[2*length-1]
    leading = Fraction(count*2**(2*length-1), factorial(2*length-1))
    return {"loop_length": length, "cycle": cycle, "minimum_native_hops": 2*length,
            "minimal_charged_path_count": count, "sum_of_path_signs": signed,
            "asymptotic_power": 2*length-1, "leading_coefficient_exact": str(leading),
            "leading_coefficient_at_unit_hopping": float(leading)}


def resolved_limit(native, paths, prediction):
    motif = Motif(native, paths, 1)
    charged = motif.charged
    start = motif.vacuum
    dest = int(motif.wilsons[0][:, start].nonzero()[0][0])
    hops = motif.hop[charged, :][:, charged]
    incoming = motif.hop[charged, start].toarray().ravel()
    outgoing = motif.hop[dest, charged].toarray().ravel()
    seed = np.zeros(motif.size)
    seed[start] = 1.
    rows = []
    for electric in (64., 256., 1024., 4096.):
        hamiltonian = motif.hamiltonian(native.MASS, electric)
        energy = eigsh(hamiltonian, k=1, which="SA", return_eigenvectors=False,
                       tol=1e-13, v0=seed)[0]
        diagonal = hamiltonian.diagonal()[charged] - energy
        term = incoming/diagonal
        coefficient = 0.
        rounds = 48
        for _ in range(rounds):
            coefficient -= outgoing @ term
            term = -(hops @ term)/diagonal
        norm_limit = 2*motif.q/diagonal.min()
        assert norm_limit < 1
        tail = np.linalg.norm(outgoing)*np.linalg.norm(term)/(1-norm_limit)
        scale = electric**prediction["asymptotic_power"]
        rows.append({"electric": electric, "scaled_projected_coefficient": float(scale*coefficient),
                     "scaled_series_tail_bound": float(scale*tail)})
    leading = prediction["leading_coefficient_at_unit_hopping"]
    assert abs(rows[-1]["scaled_projected_coefficient"]/leading-1) < .01
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    spec = spec_from_file_location("pinned_native_cp12", args.native)
    native = module_from_spec(spec)
    spec.loader.exec_module(native)
    cycles = (loop(SQUARE, 0, 1), loop(CUBE, 0, 1))
    result = []
    for paths, cycle in zip((SQUARE, CUBE), cycles):
        forward = directed_paths(native, cycle)
        reverse = directed_paths(native, cycle[::-1])
        result.append({"forward_path_count": forward, "reverse_path_count": reverse,
                       "independent_resolvent_at_cutoff_one": resolved_limit(native, paths, forward)})
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
