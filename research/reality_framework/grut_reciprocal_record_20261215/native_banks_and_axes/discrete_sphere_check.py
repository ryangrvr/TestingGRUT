"""Compare finite link alphabets at matched native seam prices."""

import argparse
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_jacobi
from scipy.stats import beta


KINDS = ("axial","corners","radius2")
MIXTURE = "moment_mix"
GAIN = 12288.


def alphabet(rank,kind):
    identity = np.eye(rank)
    if kind=="corners":
        return np.array(list(product((-1,1),repeat=rank)))/np.sqrt(rank)
    arms = np.vstack((identity,-identity)).tolist()
    if kind=="radius2":
        for i,j in combinations(range(rank),2):
            arms.extend((a*identity[i]+b*identity[j])/np.sqrt(2) for a,b in product((-1,1),repeat=2))
    elif kind==MIXTURE:
        arms.extend(alphabet(rank,"corners"))
    return np.array(arms)


def proposal_weights(rank, kind, count):
    weights = np.ones(count)
    if kind==MIXTURE:
        axial_share = 2/(rank+2)
        weights[:2*rank] = axial_share/(2*rank)
        weights[2*rank:] = (1-axial_share)/(count-2*rank)
    return weights/weights.sum()


def drift(z, weight, speed):
    probability = weight/(1-speed*z)**2
    return float(np.sum(probability*(z-speed)/(1-speed*z))/np.sum(probability))


def bias_table():
    rows = []
    for rank in (2,3,4):
        pos, weight = roots_jacobi(256,(rank-3)/2,(rank-3)/2)
        for kind in (*KINDS,MIXTURE):
            a = alphabet(rank,kind)
            mass = proposal_weights(rank,kind,len(a))
            assert np.max(abs((a.T*mass) @ a-np.eye(rank)/rank))<1e-14
            if kind==MIXTURE:
                assert abs(mass@a[:,0]**4-3/(rank*(rank+2)))<1e-14
                assert abs(mass@(a[:,0]*a[:,1])**2-1/(rank*(rank+2)))<1e-14
            for direction in (np.eye(rank)[0],np.ones(rank)/np.sqrt(rank)):
                aim = a@direction
                for speed in (.001,.4,.8,.97):
                    rows.append({"rank":rank,"alphabet":kind,"record_boost":speed,
                                 "boost_orientation":"axis" if direction[0]==1 else "diagonal",
                                 "exact_sum_mean_outward":drift(aim,mass,speed),
                                 "continuous_sphere_mean_outward":drift(pos,weight,speed)})
    return rows


def interval(hits, count, alpha):
    return [0. if hits==0 else float(beta.ppf(alpha,hits,count-hits+1)),
            1. if hits==count else float(beta.ppf(1-alpha,hits+1,count-hits))]


def run(directory):
    rows=[]
    trials = list(product((2,3,4),KINDS,("transport","aligned")))
    trials.extend(product((2,3,4),(MIXTURE,),("transport","aligned")))
    for j,(rank,kind,protocol) in enumerate(trials):
        raw=np.loadtxt(directory/f"d{rank}_{kind}_{protocol}.txt")
        weights=np.random.default_rng(8741+j).exponential(size=len(raw))
        readings=[]
        for i,label in enumerate(("within_1e9_paired_ticks","within_simulated_seam_age")):
            exposure=GAIN*raw[:,i]
            hits=int(np.sum(weights<=exposure))
            low,high=interval(hits,len(raw),.01/(4*len(trials)))
            readings.append({"window":label,"rao_blackwell_estimate":float(np.mean(-np.expm1(-exposure))),
                             "bernoulli_passes":hits,"ideal_simultaneous_interval":[low,high],
                             "with_summable_finite_clock_allowance":[max(0.,low-.01),min(1.,high+.01)]})
        rows.append({"rank":rank,"alphabet":kind,"directions":len(alphabet(rank,kind)),
                     "frame_protocol":protocol,"independent_paths":len(raw),
                     "seam_ages":32768 if protocol=="transport" else 24576,
                     "median_rapidity_at_maturity":float(np.median(np.arccosh(raw[:,3]))),
                     "median_rapidity_at_age_stop":float(np.median(np.arccosh(raw[:,2]))),
                     "largest_frame_time_component_defect_before_projection":float(raw[:,4].max()),
                     "pass_windows":readings})
    return {"maturity":8192,"gain":GAIN,"paired_tick_horizon":10**9,
            "simultaneous_confidence_for_finite_windows":.99,"angular_mean":bias_table(),"cases":rows}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samples",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(a.samples),indent=2)+"\n")


if __name__=="__main__":
    main()
