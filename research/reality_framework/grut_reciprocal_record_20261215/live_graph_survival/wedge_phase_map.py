"""Compare cubic geometry to a wedge-exclusive native graph competitor."""

import argparse
from collections import deque
import json
from math import comb
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import eigsh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "native_geometry"))
from native_band import (binomial_weight, cube_edges, even_trace_series_bound,
                         hopping_band, load_cp12, realized_chain)
from coupled_graph import Family


def neighbors(count, edges):
    adjacency = [set() for _ in range(count)]
    for i, j, *_ in edges:
        adjacency[i].add(j)
        adjacency[j].add(i)
    return adjacency


def wedge_counts(adjacency):
    corner_counts = {}
    opposite_balance = 0
    for node, nearby in enumerate(adjacency):
        compatible = dict.fromkeys(nearby, 0)
        for tip in sorted(nearby):
            for other in sorted(nearby):
                if tip>=other:
                    continue
                repetitions = len(adjacency[tip] & adjacency[other])-1
                corner_counts[repetitions] = corner_counts.get(repetitions, 0)+1
                if repetitions==1:
                    compatible[tip] += 1
                    compatible[other] += 1
        opposite_balance += sum((4-value)**2 for value in compatible.values())
    overlap = sum(comb(w, 2)*count for w, count in corner_counts.items())
    squares = sum(w*count for w, count in corner_counts.items())//4
    return {"corner_count_by_plaquette_multiplicity": corner_counts,
            "shared_wedge_pairs": overlap, "simple_squares": squares,
            "four_compatible_partners_deficit": opposite_balance}


def hypercube_block(degree):
    edges = []
    for site in range(1 << degree):
        for axis in range(degree):
            target = site ^ (1 << axis)
            if site<target:
                sign = (-1)**(site & ((1 << axis)-1)).bit_count()
                edges.append((site, target, sign))
    return edges


def hypercube_chain(degree, count):
    block = 1 << degree
    assert count%block==0
    blocks = count//block
    local = [edge for edge in hypercube_block(degree) if edge[:2]!=(0, 1)]
    result = [(block*a+i, block*a+j, sign) for a in range(blocks) for i, j, sign in local]
    result.extend((block*a, block*((a+1) % blocks)+1, 1) for a in range(blocks))
    center, visited = 2, {2}
    local_adjacency = neighbors(block, local)
    todo = deque([(center, 0)])
    radius = 0
    max_chord = 0
    parent, depth = {center: None}, {center: 0}
    while todo:
        node, distance = todo.popleft()
        radius = max(radius, distance)
        for following in sorted(local_adjacency[node]):
            if following not in visited:
                visited.add(following)
                todo.append((following, distance+1))
                parent[following], depth[following] = node, distance+1
    assert len(visited)==block
    cycles = []
    for start, end, _ in local:
        if parent[start]==end or parent[end]==start:
            continue
        i, j = start, end
        length = 1
        while i!=j:
            if depth[i]>=depth[j]:
                i = parent[i]
            else:
                j = parent[j]
            length += 1
        cycles.append(length)
        max_chord = max(max_chord, length)
    return result, blocks, sum(cycles)/block, max_chord, radius


def matrix_band(edges, count, degree, mass, hop):
    adjacency = np.zeros((count, count), complex)
    for i, j, sign in edges:
        adjacency[i, j], adjacency[j, i] = sign, np.conjugate(sign)
    spectrum = np.linalg.eigvalsh(adjacency)
    return {"second_moment": float(np.mean(spectrum**2)), "fourth_moment": float(np.mean(spectrum**4)),
            "sixth_moment": float(np.mean(spectrum**6)), "maximum_absolute_eigenvalue": float(np.max(abs(spectrum))),
            "matter_energy_per_vertex": float(hopping_band(adjacency, degree, mass, hop)/count)}


def certificate(mass, hop, degree, blocks, cycle_density, fourth, sixth):
    scale = np.sqrt(mass**2+degree*hop**2)
    x = hop**2/scale**2
    band = binomial_weight(4)*scale*x**4*(degree**2+degree-fourth)
    tail = binomial_weight(6)*scale*x**6*sixth/(1-x*x*(degree+2*np.sqrt(degree-1)))
    center = band-tail
    wrap = 2*scale*binomial_weight(4*blocks)*(degree*x)**(4*blocks)/(1-degree*x)
    dispersion = scale*even_trace_series_bound(4, degree*x, 2)
    rewire = 1e-7

    def score(electric):
        def derivative(m):
            return (-dispersion/(m+1)**2
                    +electric*cycle_density/4*(.5-.5/(2*m-1)**2))
        if derivative(2.)>=0:
            trial = 2.
        else:
            right = 2.
            while derivative(right)<0:
                right *= 2
            trial = brentq(derivative, 2., right)
        packets = (2*max(1, int(trial/2)), 2*max(1, int(trial/2)+1))
        controls = []
        for power in packets:
            phase = dispersion/(power+1)
            # Two leg angles per edge in every short chord. The Slater
            # contribution uses the bound proved in the native_geometry audit.
            variance = (cycle_density*power**2/(2*(2*power-1))+40*degree*(hop/mass)**2)
            kinetic = electric*variance/2
            margin = center-wrap-phase-kinetic-rewire*degree/2
            controls.append((margin, power, phase, kinetic))
        return max(controls)

    threshold = brentq(lambda le: score(np.exp(le))[0], np.log(1e-14), np.log(1e-6))
    scan = []
    for electric in (1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-6, .02, .25):
        margin, power, phase, kinetic = score(electric)
        scan.append({"electric": electric, "optimal_even_packet_power": power,
                     "band_spread_upper_bound": phase, "electric_price_upper_bound": kinetic,
                     "certified_advantage_lower_bound": margin,
                     "chain_cubical_energy_order_certified": bool(margin>0)})
    assert scan[2]["chain_cubical_energy_order_certified"]
    return {"parameters": {"mass": mass, "hop": hop, "rewire": rewire},
            "static_band_advantage_bound": center,
            "ring_holonomy_penalty_upper_bound": wrap,
            "last_positive_bound_at_electric": float(np.exp(threshold)), "finite_electric_sweep": scan}


def topology():
    side, count, degree = 8, 8**3, 6
    start, end, _, _, signs = cube_edges(side)
    cubic = list(zip(start, end, signs))
    chain, blocks, cycle_density, maximum_cycle, tree_radius = hypercube_chain(degree, count)
    graphs = {}
    for name, edges in (("cube", cubic), ("hypercube_ring", chain)):
        nearby = neighbors(count, edges)
        assert all(len(row)==degree for row in nearby)
        visited, work = {0}, [0]
        while work:
            remaining = nearby[work.pop()]-visited
            visited.update(remaining)
            work.extend(remaining)
        assert len(visited)==count
        census = wedge_counts(nearby)
        assert census["shared_wedge_pairs"]==0
        graphs[name] = {**census, **matrix_band(edges, count, degree, 1., .5)}
    competing = graphs["hypercube_ring"]
    assert abs(competing["fourth_moment"]-36.625)<1e-12 and abs(competing["sixth_moment"]-227.25)<1e-11
    assert competing["matter_energy_per_vertex"]<graphs["cube"]["matter_energy_per_vertex"]
    assert graphs["cube"]["four_compatible_partners_deficit"]==0
    assert competing["four_compatible_partners_deficit"]>0

    old_loops = (comb(6, 2)**2-(6-1)**2)/12
    old_wedges = ((6-1)*((6-1)*comb(6-2, 2)+comb(6-1, 2)**2)
                  +comb(6-1, 2)**2)/6
    old_blocks = 18
    previous = realized_chain(6, degree, 1., .5)
    assert 216==old_blocks*12 and abs(old_wedges-125)<1e-12
    # Static difference at the same site count as the previous chain.
    c0, c1, _, _, phases = cube_edges(6)
    old_cube = matrix_band(zip(c0, c1, phases), 216, 6, 1., .5)
    return {"cubic_side": side, "vertices": count, "edges_on_each_graph": 3*count,
            "frozen_pi_flux_bands": graphs, "hypercube_blocks": blocks,
            "maximum_short_chord_length": maximum_cycle, "tree_radius": tree_radius,
            "short_chord_length_per_vertex": cycle_density,
            "per_vertex_mismatch_lower_bound": ((competing["simple_squares"]-graphs["cube"]["simple_squares"])
                                               /((degree-1)*count)),
            "static_price_of_opposite_partner_control": (
                graphs["cube"]["matter_energy_per_vertex"]-competing["matter_energy_per_vertex"]
            )*count/competing["four_compatible_partners_deficit"],
            "dense_chain_control": {"squares_per_vertex": old_loops, "shared_wedges_per_vertex": old_wedges,
                                    "static_penalty_price_for_matching_cube": (
                                        old_cube["matter_energy_per_vertex"]-previous["matter_band_per_vertex"]
                                    )/old_wedges},
            "certificate": certificate(1., .5, degree, blocks, cycle_density,
                                       competing["fourth_moment"], competing["sixth_moment"])}


def all_equal_magnitude_corner(geometry, electric):
    """Evaluate the inherited fourth-order Pauli coefficient at unit Gauss flux."""
    incidence = neighbors(max(max(i, j) for i, j, _ in geometry)+1, geometry)
    unused = [set(adj) for adj in incidence]
    directions = []
    # Repeated Euler circuits orient each used edge once, with balanced in/out degree.
    for node in range(len(incidence)):
        route = [node]
        while route:
            last = route[-1]
            if not unused[last]:
                route.pop()
                continue
            target = min(unused[last])
            directions.append((last, target))
            unused[last].remove(target)
            unused[target].remove(last)
            route.append(target)
    weights = [[] for _ in incidence]
    delta = 2+electric/2
    energy2 = energy4 = 0.
    conflict = lambda a, b: (a+b)/(a*a*b*b)
    for a, b in directions:
        plus, minus = delta+electric, delta-electric
        weights[a].append(plus)
        weights[b].append(minus)
        energy2 -= 1/plus+1/minus
        energy4 += 1/plus**3+1/minus**3+conflict(plus, minus)
    for row in weights:
        assert row.count(delta+electric)==row.count(delta-electric)==3
        energy4 += sum(conflict(row[i], row[j]) for i in range(6) for j in range(i))
    return np.array([energy2, energy4])/len(incidence)


def corner_control():
    a, b, _, _, polar = cube_edges(8)
    cube = list(zip(a, b, polar))
    tube, _, _, _, _ = hypercube_chain(6, 8**3)
    result = []
    for electric in (.0001, .02, .25, 1., 2.):
        first, second = all_equal_magnitude_corner(cube, electric), all_equal_magnitude_corner(tube, electric)
        assert np.max(abs(first-second))<5e-12
        result.append({"electric": electric, "cube_coefficients_J2_J4": first.tolist(),
                       "chain_coefficients_J2_J4": second.tolist(),
                       "largest_difference": float(np.max(abs(first-second)))})
    return result


def angle_twist_control(model):
    family = Family(model, 4, 4, 2)
    operator = family.matrix(1., .25, .1).tocoo()
    flux = np.array([state[2] for state in family.states])
    rng = np.random.default_rng(251)
    phase = rng.uniform(-np.pi, np.pi, size=flux.shape[1])
    angle = flux @ phase
    difference = flux[operator.row]-flux[operator.col]
    step = (family.mask[operator.row]==family.mask[operator.col]) & (operator.row!=operator.col)
    assert np.all(np.sum(abs(difference[step]), axis=1)==1)
    assert not difference[~step].any()
    phased_entries = operator.data.astype(complex)
    phased_entries[step] *= np.exp(1j*(difference[step] @ phase))
    gauge_conjugation = operator.data*np.exp(1j*(angle[operator.row]-angle[operator.col]))
    discrepancy = float(np.max(abs(phased_entries-gauge_conjugation)))
    turned = operator.copy()
    turned.data = phased_entries
    initial = rng.normal(size=len(angle))
    first = eigsh(operator.tocsr(), k=8, which="SA", v0=initial, return_eigenvectors=False)
    second = eigsh(turned.tocsr(), k=8, which="SA", v0=np.exp(1j*angle)*initial,
                   return_eigenvectors=False)
    difference = float(np.max(abs(np.sort(first)-np.sort(second))))
    assert discrepancy<1e-12 and difference<1e-9
    return {"basis_states": len(angle), "maximum_unitary_difference": discrepancy,
            "maximum_low_energy_change_under_leg_phases": difference}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cp12-model", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    model = load_cp12(args.cp12_model)
    results = {"matched_topology_and_wedge_certificate": topology(), "fourth_order_corner_sweep": corner_control(),
               "background_hop_phase_control": angle_twist_control(model)}
    args.output.write_text(json.dumps(results, indent=2)+"\n")


if __name__ == "__main__":
    main()
