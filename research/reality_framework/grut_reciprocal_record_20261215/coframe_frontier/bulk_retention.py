"""Finite-box graph retention and the exact neutral quantum walk."""

import argparse
import json
from math import comb
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal


SIDES = (8, 16, 32, 64)
RATE = .1


def exponential_time(eta, radial_threshold, probability):
    s = np.log(3/probability)/(radial_threshold+.5)
    return float(np.log(.5/np.tanh(s/4))/(2*eta))


def lost_square_probability(links, removed):
    removed = np.asarray(removed)
    fraction = np.ones_like(removed, dtype=float)
    for corner in range(4):
        fraction *= (links-removed-corner)/(links-corner)
    return 1-fraction


def reference_overlap(links, slots, time):
    # The top Johnson eigenspace carries almost all the preparation for sparse links.
    m = np.arange(16)
    ratios = np.ones(len(m)+1)
    for j in m:
        ratios[j+1] = ratios[j]*(links-j)/(slots-links+j+1)
    energy = -RATE/slots*((slots+1-2*links)*m+m*m)
    amplitude = (ratios[:-1]-ratios[1:]) @ np.exp(-1j*time*energy)
    return float(abs(amplitude)**2), float(2*ratios[-1])


def neutral_walk(links, slots, times):
    # Exact radial Johnson matrix, subtracting a constant from every layer.
    limit = 72
    r = np.arange(limit+1, dtype=float)
    diagonal = RATE/slots*(-slots*r+2*r*r)
    off = (-RATE/slots*(r[:-1]+1)*np.sqrt((links-r[:-1])*(slots-links-r[:-1])))
    eigen, vectors = eigh_tridiagonal(diagonal, off)
    unfinished = RATE/slots*(limit+1)*np.sqrt((links-limit)*(slots-links-limit))
    edge_upper = float(np.sum(abs(vectors[0]*vectors[-1]))) * unfinished
    # Include the residual of the computed radial evolution. The bound on
    # physical leakage in the report uses the full block, not this replay.
    radial = np.asarray(vectors, dtype=np.longdouble)
    defect = ((np.asarray(diagonal,dtype=np.longdouble)[:,None]
               -np.asarray(eigen,dtype=np.longdouble)[None,:])*radial)
    defect[:-1] += np.asarray(off,dtype=np.longdouble)[:,None]*radial[1:]
    defect[1:] += np.asarray(off,dtype=np.longdouble)[:,None]*radial[:-1]
    radial_residual = float(np.linalg.norm(defect)*np.linalg.norm(radial[0]))
    initial = -radial @ radial[0]
    initial[0] += 1
    preparation_residual = float(np.linalg.norm(initial))
    responses = []
    for time in times:
        amplitudes = vectors @ (vectors[0]*np.exp(-1j*eigen*time))
        weights = abs(amplitudes)**2
        exact, omitted = reference_overlap(links, slots, time)
        dyson = edge_upper*abs(time)
        norm_error = dyson+preparation_residual+radial_residual*abs(time)
        assert abs(weights[0]-exact)<2*norm_error+omitted+4e-12
        responses.append({"time": time, "global_exact_probability": exact,
                          "missing_edge_fraction": float((weights @ r)/links),
                          "mean_missing_plaquette_fraction": float(weights @ lost_square_probability(links,r)),
                          "boundary_leakage_estimate": dyson,
                          "state_error_estimate_including_eigenvector_residual": norm_error,
                          "return_probability_omitted_weight_bound": omitted})
    return {"radial_dimension": limit+1, "initial_state_residual": preparation_residual,
            "radial_residual_per_time": radial_residual, "time_values": responses}


def survey():
    data = []
    for side in SIDES:
        vertices = side**3
        links = 3*vertices
        slots = comb(vertices, 2)
        eta = RATE*np.sqrt(links*(slots-links))/slots
        whole = float(np.arcsin(.1)/eta)
        plaquette_mean = float(np.arcsinh(np.sqrt(.01*3*vertices/4))/eta)
        extensive_loss_threshold = int(np.ceil(.01*3*vertices/4))
        high_probability = exponential_time(eta, extensive_loss_threshold, .01)
        competitor_distance = int(np.ceil(43*vertices/320))
        chain_time = exponential_time(eta, competitor_distance, .01)
        # Any Q6-minus-one-edge block has at least nine edges absent in a cubic torus.
        # Its 235 squares outnumber the maximum 192 cubic squares on 64 vertices.
        tan = np.tan(eta*whole)
        short_block = float((1+tan**2)*tan**18/(1-tan**2))
        ratio = links/(slots-links+1)
        # Independent local Rabi switches with the same numerical rate are a locality control.
        product_local = float(np.arcsin(np.sqrt(-np.expm1(np.log(.99)/vertices)))/RATE)
        row = {"side": side, "vertices": vertices, "links": links, "exit_norm": float(eta),
               "native_exact_graph_99_percent_time_lower_bound": whole,
               "mean_intact_plaquette_fraction_99_percent_time_lower_bound": plaquette_mean,
               "one_percent_probability_of_one_percent_plaquette_loss_time_lower_bound": high_probability,
               "one_percent_wedge_exclusive_chain_time_lower_bound": chain_time,
               "short_time_any_single_hypercube_block_probability_upper_bound_at_graph_99": short_block,
               "empty_swap_all_times_exact_graph_probability_lower_bound": 1-4*ratio*(1-ratio),
               "independent_site_switch_control_graph_99_percent_time": product_local,
               "conditional_neutral_replay": neutral_walk(links,slots,(10.,whole,plaquette_mean,chain_time))}
        data.append(row)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(survey(), indent=2)+"\n")


if __name__ == "__main__":
    main()
