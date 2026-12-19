"""Replay the coarse winding comparison and evaluate its finite-volume bound."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import itertools
import json
from pathlib import Path
import subprocess
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "live_closure"), str(HERE.parent / "microscopic_closure")]
from flux_exchange_summary import (coulomb_readout, distances, effective_photon,
                                   estimate, green_function, input_data, stiffness)
from projected_sheets import write_templates


BETA = 1.6
PREPARATIONS = ("cold", "random", "temporal winding", "spatial winding")


def schedule(study):
    if study == "scan":
        for n in (16,32,64):
            for start,burn in ((0,1500),(1,30000),(2,4000)):
                yield n,8,burn,600,2,start,0.,100*n+110+start,2
        yield 16,8,4000,600,2,3,0.,1777,2
        yield 16,8,45000,600,2,1,0.,1781,2
        for n in (16,32,64):
            for start in (0,2):
                yield n,8,2400,1600,2,start,.5,100*n+160+start,2
        for start in (0,2):
            yield 16,8,2400,600,2,start,.5,1900+start,0
    elif study == "volume":
        for l in (4,6,10):
            for start,burn in ((0,1800),(1,4000 if l==4 else 32000),(2,4000)):
                yield 16,l,burn,600,2,start,0.,2000+100*l+start,2
    elif study == "pilot":
        yield 16,8,800,240,1,0,.5,1001,1
        yield 16,8,800,240,1,2,.5,1002,1
        yield 16,8,800,240,1,0,.5,1003,0
        yield 16,8,9000,520,2,1,0.,16114,1
        yield 32,8,6500,520,2,1,0.,32114,1
        yield 64,8,6500,520,2,1,0.,64114,1
    elif study == "spectrum":
        yield 16,8,12000,2400,1,0,0.,4201,2
        yield 16,8,45000,2400,1,1,0.,4202,2
    elif study == "recovery":
        yield 16,8,90000,1600,1,1,0.,4202,2


def raw_path(raw, params):
    n,l,_,_,_,_,theta,seed,mode = params
    return raw/f"z{n}_l{l}_t{round(10*theta)}_s{seed}_u{mode}.dat"


def simulations(raw, params, compiler, jobs):
    raw.mkdir(parents=True,exist_ok=True)
    for n in sorted({p[0] for p in params}):
        executable = raw/f"coarse{n}"
        subprocess.run([compiler,"-std=c++17","-O3","-ffp-contract=off",f"-DGRUT_VILLAIN_CAPACITY={n}",
                        str(HERE/"coarse_winding.cpp"),"-o",str(executable)],check=True)
    for n,l in sorted({p[:2] for p in params}):
        write_templates(l,raw/f"sheet{n}_{l}.txt",n)

    def simulate(args):
        n,l,*_ = args
        out = raw_path(raw,args)
        body = [str(raw/f"coarse{n}"),*map(str,args[1:]),str(raw/f"sheet{n}_{l}.txt"),str(out)]
        subprocess.run(body,check=True)
        print(out.name,flush=True)

    with ThreadPoolExecutor(jobs) as pool:
        for _ in pool.map(simulate,sorted(params,key=lambda p:-p[1]**4*(p[2]+16*p[3]*p[4]))):
            pass


def poisson_bound(n, l, probe_current_maximum=0):
    """Upper bound for all nonzero terms in the electric-character sum."""
    volume = 2*l**4
    scale = n*n/(32*BETA)-n*probe_current_maximum/(16*BETA)
    x = np.exp(-scale)
    # Directed plaquette cycles and, at L=4, the three straight spatial wraps.
    length_four = 12*volume + (6*volume//4 if l==4 else 0)
    # A directed simple cycle of length k is counted k times by its start.
    longer = (8*volume/(7*6))*(7*x)**6/(1-(7*x)**2)
    return float(np.expm1((length_four*x**4+longer)/(1-x**4)))


def finite_bounds():
    rows = []
    for n,l in ((16,4),(16,6),(16,8),(16,10),(32,8),(64,8)):
        free = poisson_bound(n,l)
        source = poisson_bound(n,l,1)
        rows.append({"capacity":n, "spatial_size":l, "zero_source_theta_error":free,
                     "source_numerator_correction":source,
                     "sector_distribution_total_variation_bound":free/(1-free),
                     "unit_polyakov_pair_absolute_error_bound":(source+2*free)/(1-free)})
    return rows


def transfer_from_fine_reference():
    loops = HERE.parent/"microscopic_closure"/"confirmed_winding_results.json"
    archived = json.loads(loops.read_text())["harmonic_heatbath_targets"]
    high = next(a["unfiltered_combination"] for a in archived
                if a["spatial_length"]==8 and a["external_flux_quanta"]==0.)
    bound = next(a for a in finite_bounds() if a["capacity"]==16 and a["spatial_size"]==8)
    coarse = bound["unit_polyakov_pair_absolute_error_bound"]
    y = np.asarray(high["polyakov_pair_correlators"])
    error = np.asarray(high["blocked_correlator_errors"])
    row = high["finite_box_fit"]
    scores = []
    for multiples in (0,1,4):
        spread = coarse+multiples*error
        assert np.all(spread < y)
        shifted_potential_error = -np.log1p(-spread/y)/16
        rms = float(np.linalg.norm(shifted_potential_error)/np.sqrt(len(y)))
        scores.append({"blocked_errors_added":multiples,"rms_potential_change_bound":rms,
                       "periodic_coulomb_rms_upper":row["coulomb_rms_residual"]+rms,
                       "linear_rms_lower":max(0.,row["linear_rms_residual"]-rms)})
    rho = (1+bound["zero_source_theta_error"])/(1-bound["zero_source_theta_error"])
    return {"fine_reference_capacity":1152,"ref_data_path":str(loops.relative_to(HERE.parent)),
            "fine_reference_helicity":high["mean_helicity"],
            "coarse_helicity_interval_at_fixed_fine_mean":
                [BETA-rho*(BETA-high["mean_helicity"]),BETA-(BETA-high["mean_helicity"])/rho],
            "fit_transfer_using_fine_reference_mean_and_error_sensitivity":scores}


def effective_count(indicator):
    centered = indicator-np.mean(indicator)
    if not np.any(centered):
        return 0.
    corr = np.correlate(centered,centered,mode="full")[len(centered)-1:]
    pairs = (corr[1:-1:2]+corr[2::2])/corr[0]
    ends = np.flatnonzero(pairs<=0)
    positive = pairs[:ends[0]] if ends.size else pairs
    return float(len(centered)/(1+2*np.sum(positive)))


def photon_estimate(series, time):
    def statistic(values):
        frequency = effective_photon(values[:,24:28].mean(axis=0),time)
        return np.nan if frequency is None else frequency

    center,error = estimate(series,statistic)
    return tuple(float(x) if np.isfinite(x) else None for x in (center,error))


def charge_with_linear_term(series, length):
    offsets = distances(length)
    kernel = np.column_stack((np.ones(len(offsets)),-green_function(length,offsets),
                              np.linalg.norm(offsets,axis=1)))

    def fit(values):
        mean = values[:,28:].mean(axis=0)
        if np.min(mean)<=0:
            return np.full(3,np.nan)
        return np.linalg.lstsq(kernel,-np.log(mean)/(2*length),rcond=None)[0]

    coefficients,errors = estimate(series,fit)
    if not np.isfinite(errors).all():
        return None
    return {"coulomb_coefficient":coefficients[1],"linear_term":coefficients[2],
            "coulomb_blocked_error":errors[1],"linear_blocked_error":errors[2]}


def load_run(path, params):
    n,l,burn,samples,stride,start,theta,seed,mode = params
    series,_,_,digest = input_data(path)
    assert len(series) == samples
    tags = {}
    diagnostics = []
    for line in path.read_text().splitlines():
        tag,*values = line.split()
        if tag == "D":
            diagnostics.append([int(x) for x in values])
        elif tag != "M":
            tags[tag] = values
    currents, sweeps = np.array(diagnostics).T
    first_clear = sweeps[currents==0]
    hmean,herr = estimate([series],lambda x: stiffness(x,2*l**4).mean())
    lines,points = estimate([series],lambda x: x[:,24:28].mean(axis=0))
    gap,gap_error = photon_estimate([series],2*l)
    row = {"capacity":n,"spatial_size":l,"twist_quanta":theta, "start":PREPARATIONS[start], "seed":seed,
           "initial_winding":[float(x) for x in tags["I"]],"cycle":mode,
           "burn_minimum_sweeps":burn,"first_scored_sweep":int(sweeps[0]),"target_visits_stride":stride,
           "measurements":samples, "target_chains_sha256":digest,
           "mean_helicity":hmean,"blocked_helicity_error":herr,
           "helicity_by_orientation":stiffness(series,2*l**4).tolist(),
           "monopole_free_fraction":float(np.mean(currents==0)),
           "first_scored_sweep_without_monopoles":int(first_clear[0]) if first_clear.size else None,
           "monopole_free_fraction_by_five_blocks":np.mean(currents.reshape(5,-1)==0,axis=1).tolist(),
           "rms_winding":np.sqrt(np.mean(series[:,18:24]**2,axis=0)).tolist(),
           "sample_sector_counts_0_minus1_other_then_minus1_to_0_and_0_to_minus1":list(map(int,tags["S"])),
           "sector_effective_sample_count":effective_count(np.rint(series[:,20])==0),
           "effective_photon_gap":gap,"blocked_gap_error":gap_error,
           "magnetic_correlations":lines,"blocked_magnetic_errors":points,
           "seam_energy_check_error":float(tags["K"][0]),"total_sweeps":int(tags["K"][1]),
           "accepted_monopole_elementary_and_ribbon_moves":list(map(int,tags["K"][2:])),
           "cycle_winding_changes_accepted_attempted_by_orientation":
               np.asarray(list(map(int,tags["J"]))).reshape(6,3).tolist()}
    if theta == 0.:
        row.update(coulomb_readout([series],l,2*l))
    return row,series


def summarize(raw, params):
    groups = {}
    for args in params:
        n,l,*_ = args
        theta,_,mode = args[-3:]
        groups.setdefault((n,l,theta,mode),[]).append(load_run(raw_path(raw,args),args))
    output = []
    for (n,l,theta,mode),results in groups.items():
        runs,series = map(list,zip(*results))
        conflicts = []
        spectroscopy = []
        charges = []
        for a,b in itertools.combinations(runs,2):
            diff = abs(a["mean_helicity"]-b["mean_helicity"])
            errors = np.hypot(a["blocked_helicity_error"],b["blocked_helicity_error"])
            if (diff > .03+4*errors or abs(a["monopole_free_fraction"]-b["monopole_free_fraction"])>.05):
                conflicts.append([a["seed"],b["seed"]])
            gap_error = (a["blocked_gap_error"],b["blocked_gap_error"])
            if None not in gap_error and np.hypot(*gap_error)>0:
                gap_diff = abs(a["effective_photon_gap"]-b["effective_photon_gap"])/np.hypot(*gap_error)
                spectroscopy.append({"seeds":[a["seed"],b["seed"]],"difference_in_blocked_errors":float(gap_diff)})
            if "finite_box_fit" in a and "finite_box_fit" in b:
                fa,fb = a["finite_box_fit"],b["finite_box_fit"]
                value = abs(fa["coulomb_coefficient"]-fb["coulomb_coefficient"])
                error = np.hypot(fa["coulomb_coefficient_block_error"],fb["coulomb_coefficient_block_error"])
                charges.append({"seeds":[a["seed"],b["seed"]],"difference_in_blocked_errors":float(value/error)})
        row = {"capacity":n,"L":l,"twist":theta,"cycle":mode,"runs":runs,
               "unfiltered_twist_or_monopole_start_disagreements":conflicts,
               "largest_spectrum_start_disagreement":max(spectroscopy,key=lambda r:r["difference_in_blocked_errors"],
                                                         default=None),
               "largest_charge_start_disagreement":max(charges,key=lambda r:r["difference_in_blocked_errors"],
                                                       default=None),
               "free_photon_gap":float(2*np.arcsinh(np.sin(np.pi/l)))}
        if theta==.5:
            row["both_sector_directions_sampled_in_every_start"] = all(
                min(r["sample_sector_counts_0_minus1_other_then_minus1_to_0_and_0_to_minus1"][-2:])>0 for r in runs)
        if theta == 0. and not conflicts:
            h, dh = estimate(series,lambda a: stiffness(a,2*l**4).mean())
            gap,dgap = photon_estimate(series,2*l)
            row["all_target_samples"] = {"helicity":h,"helicity_error":dh,"gap":gap,"gap_error":dgap,
                                         "combined_coulomb_and_linear_fit":charge_with_linear_term(series,l),
                                         **coulomb_readout(series,l,2*l)}
        output.append(row)
    return {"coarse_theta_bounds":finite_bounds(),"fine_reference_transfer":transfer_from_fine_reference(),
            "periodic_trials":output}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--study",choices=("pilot","scan","volume","spectrum","recovery"),default="scan")
    parser.add_argument("--replay",action="store_true")
    parser.add_argument("--cxx",default="g++")
    parser.add_argument("--jobs",type=int,default=6)
    args = parser.parse_args()
    params = list(schedule(args.study))
    if args.replay:
        simulations(args.raw,params,args.cxx,args.jobs)
    args.output.write_text(json.dumps(summarize(args.raw,params),indent=2)+"\n")


if __name__ == "__main__":
    main()
