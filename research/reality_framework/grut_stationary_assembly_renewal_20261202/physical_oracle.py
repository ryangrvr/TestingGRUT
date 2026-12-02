"""Label-resolved construction of the stock-triggered sequence from register moves."""

from itertools import combinations
from math import sqrt
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.sparse import coo_matrix

from assembly import evolve, real_symmetric, TOLERANCE
from coordination import delivery_index, operator, path_weights
from renewal import parse_physical_bits, stored_energy


def free_sites(n, graph):
    root, cap, tail = graph
    return set(range(n)).difference((root,) + cap + tail)


def first_graphs(n):
    for root in range(n):
        for cap in combinations(sorted(set(range(n)) - {root}), 2):
            for child in set(range(n)) - {root, *cap}:
                yield root, cap, (child,)


def cap_vertices(graph):
    root, cap, _ = graph
    return (root,) + cap


def shifted_graph(graph, perm):
    root, cap, tail = graph
    return perm[root], tuple(sorted(perm[x] for x in cap)), tuple(perm[x] for x in tail)


def reindex_bits(old, new, bits, perm):
    occupied = {perm[x] for k, x in enumerate(cap_vertices(old)) if (bits >> k) & 1}
    return sum(1 << k for k, v in enumerate(cap_vertices(new)) if v in occupied)


def transform(state, perm):
    stage = state[0]
    if stage == "seed":
        return state
    graph = state[1]
    new = shifted_graph(graph, perm)
    if stage in ("growth", "return"):
        return (stage, new) + state[2:]
    if stage == "repair":
        _, _, bits, tape = state
        return stage, new, reindex_bits(graph,new,bits,perm), tuple(perm[x] for x in tape)
    _, _, tape, depth, tag = state
    return stage, new, tuple(perm[x] for x in tape), depth, tag


def allowed_forward(n, history, state):
    stage = state[0]
    if stage == "seed":
        children = list(first_graphs(n))
        for child in children:
            yield ("growth", child), 1 / sqrt(len(children))
        return
    graph = state[1]
    length = len(graph[2])
    if stage == "growth":
        available = free_sites(n, graph)
        if not available:
            yield ("return", graph, length), 1.
        else:
            for child in available:
                yield ("growth", graph[:2] + (graph[2] + (child,),)), 1/sqrt(len(available))
    elif stage == "return":
        depth = state[2]
        if depth:
            yield (stage, graph, depth-1), 1.
        else:
            yield ("repair", graph, 7*history, ()), 1.
    elif stage == "repair":
        _, _, bits, tape = state
        _, defect = parse_physical_bits(bits)
        if defect:
            site = cap_vertices(graph)[defect-1]
            yield (stage, graph, bits ^ (1 << (defect-1)), tape + (site,)), 1.
        elif len(tape) < 2:
            for i in range(3):
                yield (stage, graph, bits ^ (1 << i), tape), 1/sqrt(3)
        else:
            logical, _ = parse_physical_bits(bits)
            yield ("send", graph,tape,1,logical), 1.
    else:
        _, _, tape, depth, read = state
        if depth < length:
            yield (stage, graph,tape,depth+1,read), 1.


def grade(state, radius):
    stage = state[0]
    if stage == "seed":
        return 0
    if stage == "growth":
        return len(state[1][2])
    if stage == "return":
        return 2*radius + 1 - state[2]
    if stage == "repair":
        _, syndrome = parse_physical_bits(state[2])
        return 2*radius + 2 + 2*len(state[3]) + int(syndrome > 0)
    return 2*radius + 6 + state[3]


def energy(state):
    if state[0] == "repair":
        return stored_energy(state[3], parse_physical_bits(state[2])[1], 2)
    if state[0] == "send":
        return 2 * len(state[2])
    return 4


def enumerate_registers(n, history):
    ready = ("seed",)
    states = [ready]
    names = {ready: 0}
    rows, cols, rates = [], [], []
    for i,state in enumerate(states):
        for target,strength in allowed_forward(n,history,state):
            if target not in names:
                names[target] = len(states)
                states.append(target)
            rows.append(i)
            cols.append(names[target])
            rates.append(strength)
    assert len(set(cols)) == len(cols) == len(states) - 1
    assert all(energy(states[i])==energy(states[j])==4 for i,j in zip(rows,cols))
    h = real_symmetric(len(states),np.array(rows),np.array(cols),np.array(rates))
    return states,names,h


def trial(n, history):
    R = n - 3
    time = 1.3 * R
    states,names,h = enumerate_registers(n,history)
    grades = np.array([grade(state,R) for state in states])
    density = np.bincount(grades)
    projector = coo_matrix((1/np.sqrt(density[grades]),(np.arange(len(states)),grades)),
                          shape=(len(states),len(density))).tocsr()
    reference = operator(path_weights(R))
    error = h @ projector-projector @ reference
    intertwining = float(np.max(np.abs(error.data),initial=0.))
    assert intertwining < TOLERANCE

    # Check covariance under a transposition that exchanges possible cap and free sites.
    perm = list(range(n))
    perm[0],perm[-1] = perm[-1],perm[0]
    moved = np.array([names[transform(state,perm)] for state in states])
    gap = h[moved,:][:,moved]-h
    assert len(gap.data) == 0
    ideal = projector @ evolve(reference,0,time)
    actual = evolve(h,0,time)
    difference = float(np.linalg.norm(actual-ideal))
    assert difference < TOLERANCE
    distribution = np.abs(actual)**2
    detector = np.zeros(3)
    for probability,state,k in zip(distribution,states,grades):
        result = 0 if k<delivery_index(R) else (1+state[-1])
        detector[result] += probability
    return {"N":n,"true_history":history,"labelled_states":len(states),
            "invariance_residual":intertwining,"time_evolution_residual":difference,
            "arrival_and_label_outcomes":detector.tolist()}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    rows=[trial(n,b) for n in (5,6) for b in (0,1)]
    for first,second in zip(rows[::2],rows[1::2]):
        a,b=np.array(first["arrival_and_label_outcomes"]),np.array(second["arrival_and_label_outcomes"])
        distance=float(np.sum(np.abs(a-b))/2)
        assert abs(distance-a[1])<TOLERANCE and abs(distance-b[2])<TOLERANCE
        assert a[2]<TOLERANCE and b[1]<TOLERANCE
        first["raw_classical_contrast_with_reference_arm"]=distance
    args.output.write_text(json.dumps({"rows":rows},indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
