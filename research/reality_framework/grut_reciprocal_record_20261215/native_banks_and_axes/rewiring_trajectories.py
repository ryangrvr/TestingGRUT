"""Operationally separate native coherent retention from fixed-rate defect paths."""

import argparse
import json
from math import comb
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.stats import binom


RATE=.1
SIDES=(8,16,32,64)


def tile_survival(tiles, bad_limit, time):
    """Continuous path survival for observed, independent two-way switches."""
    j = np.arange(bad_limit+1)
    generator = diags([RATE*(tiles-j[:-1]), -RATE*tiles*np.ones(len(j)), RATE*j[1:]],
                      [-1,0,1],shape=(len(j),len(j)),format="csr")
    zero = np.zeros(len(j))
    zero[0] = 1.
    # Killed at the first violation, since birth out of the last layer
    # still contributes to the diagonal and has no retained destination.
    probability = float(np.sum(expm_multiply(time*generator,zero)))
    assert -1e-10<=probability<=1+1e-10
    return min(1.,max(0.,probability))


def tile_control(side):
    n = side**3
    # One complete 2-by-2 face at a corner of each disjoint 4^3 tile.
    # Removing both parallel x edges destroys exactly seven old squares.
    tiles = n//64
    allowance = int(np.floor(.01*3*n/7))
    whole = np.arccos(.99**(1/(2*tiles)))/RATE
    crossing_time = brentq(lambda t: tile_survival(tiles,allowance,t)-.99,0.,8.,xtol=1e-8)
    rows = []
    for time in (.25,1.,2.,3.,4.):
        occurring = -np.expm1(-RATE*time)
        odd = -np.expm1(-2*RATE*time)/2
        ever_all_safe = binom.cdf(allowance,tiles,occurring)
        snapshot_safe = binom.cdf(allowance,tiles,odd)
        path_safe = tile_survival(tiles,allowance,time)
        assert ever_all_safe-1e-10<=path_safe<=snapshot_safe+1e-10
        rows.append({"time":time,"probability_of_continuous_99_percent_plaquette_retention":path_safe,
                     "instantaneous_plaquette_retention_probability":float(snapshot_safe),
                     "no_more_than_allowance_of_tiles_ever_switched":float(ever_all_safe)})
    return {"number_of_disjoint_motifs":tiles,"missing_original_squares_per_switched_motif":7,
            "coherent_exact_adjacency_99_percent_time":float(whole),
            "observed_first_violation_1_percent_time":float(crossing_time),"trajectories":rows}


def case(side):
    n = side**3
    q=3*n
    slots=comb(n,2)
    gamma=RATE
    vacancy=slots-q
    matrix_element=gamma/slots
    removal_destinations = 6*vacancy
    new_incident_destinations = (q-6)*(n-1-6)
    local=matrix_element*np.sqrt(removal_destinations)
    star=matrix_element*np.sqrt(removal_destinations+new_incident_destinations)
    eta=matrix_element*np.sqrt(q*vacancy)
    flat_rate_gamma=RATE*slots/np.sqrt(6*vacancy)
    fixed_eta=flat_rate_gamma*np.sqrt(q*vacancy)/slots
    t=np.arcsin(.1)/eta
    check=[]
    for frames in (1,16,256):
        dt=t/frames
        # Conditional inspections preserve the entire matter subspace of the adjacency.
        prob=np.exp(2*frames*np.log(np.cos(eta*dt)))
        check.append({"inspections_over_same_interval":frames,"conditional_pass_lower_bound":float(prob)})
    return {"side":side,"vertices":n,"formed_edges":q,"available_labels":slots,
            "native_single_swap_amplitude":matrix_element,
            "native_prepared_empty_vertex_incident_loss_norm":float(local),
            "native_prepared_empty_entire_star_change_norm":float(star),
            "native_classical_row_hazard_emulation_per_edge":float(matrix_element*vacancy),
            "native_arbitrary_matter_snapshot_t99_lower_bound":float(t),
            "native_empty_jump_control_exact_graph_first_exit_1_percent_time":
                float(-np.log(.99)/(matrix_element*vacancy*q)),
            "gamma_for_fixed_vertex_loss_norm":float(flat_rate_gamma),
            "rescaled_snapshot_t99_lower_bound":float(np.arcsin(.1)/fixed_eta),
            "rescaled_mean_plaquette_99_percent_time_lower_bound":float(
                np.arcsinh(np.sqrt(.01*3*n/4))/fixed_eta),
            "monitored_native_reference_graph":check,
            "finite_range_constant_rate_control":tile_control(side)}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps([case(s) for s in SIDES],indent=2)+"\n")


if __name__=="__main__":
    main()
