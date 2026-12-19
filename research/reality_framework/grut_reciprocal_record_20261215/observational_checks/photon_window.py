"""Translate collaboration limits and compute the matched photon comparisons."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


HBAR_C = 1.973269804e-16  # GeV m
TESLA_IN_GEV2 = 1.95e-16
CMS_TABLE = "https://www.hepdata.net/download/table/ins2861858/Figure%209/2/json"
BELLE_PAPER = "https://arxiv.org/pdf/2607.07800v1"
BELLE_SAMPLES = (.18,.2,.25,.3,.4,.65,.7,.85,.9,1.,1.5,2.,3.,4.,5.,6.,7.,8.,9.,9.5)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cms_points(path):
    data = json.loads(path.read_text())
    assert data["doi"] == "10.17182/hepdata.155674.v2/t9"
    rows = []
    closure = []
    for point in data["values"]:
        mass = float(point["x"][0]["value"])
        observed, expected = (float(v["value"]) for v in point["y"])
        if observed == expected == .1:
            closure.append(mass)
        else:
            rows.append({"mass_gev":mass,"observed_limit_gev_inverse":observed,
                         "expected_limit_gev_inverse":expected})
    assert closure == [5.,100.] and len(rows)==10
    return {"source":CMS_TABLE,"doi":data["doi"],"source_sha256":sha256(path),
            "discarded_exclusion_polygon_closures_gev":closure,"kind":"tabulated",
            "points":rows}


def belle_points(path):
    import fitz

    with fitz.open(path) as pdf:
        page = pdf[4]
        paths = page.get_drawings()
        chart = paths[293]["rect"]
        assert abs(chart.x0-359.12424)<1e-4 and "Figure 3" in page.get_text()
        # Major decade tick positions in the Fig. 3 vector axes.
        x_at_1 = paths[321]["rect"].x0
        x_decade = paths[326]["rect"].x0-x_at_1
        y_at_minus5 = paths[389]["rect"].y0
        y_decade = y_at_minus5-paths[395]["rect"].y0
        regions = [paths[i]["items"] for i in (306,307,308)]
        for index in (306,307,308):
            assert np.max(abs(np.asarray(paths[index]["fill"])-[0.,.5882353,.509804]))<1e-6
        result = []
        for mass in BELLE_SAMPLES:
            x = x_at_1+x_decade*math.log10(mass)
            for band,items in enumerate(regions):
                crossing = [p.y+(q.y-p.y)*(x-p.x)/(q.x-p.x) for op,p,q in items
                            if op=="l" and p.x!=q.x and min(p.x,q.x)<=x<=max(p.x,q.x)]
                if len(crossing)>=2:
                    lower_edge = max(crossing)
                    coupling = 10**(-5+(y_at_minus5-lower_edge)/y_decade)
                    result.append({"mass_gev":mass,"observed_limit_gev_inverse":coupling,
                                   "avoid_interpolation_across_region":band})
                    break
        assert len(result)==len(BELLE_SAMPLES)
    return {"source":BELLE_PAPER,"figure":3,"kind":"digitized vector path",
            "source_sha256":sha256(path),"points":result}


def width(mass,coupling):
    return coupling**2*mass**3/(64*math.pi)


def prompt_interval(mass,limit,even_over_odd=1.):
    base = math.sqrt(mass/limit)
    scale = ((1+even_over_odd)/2)**.25
    return [base*scale,base*scale*2**.25]


def flight(mass,momentum,coupling,entry,exit_):
    decay_length = HBAR_C*momentum/(mass*width(mass,coupling))
    fraction = math.exp(-entry/decay_length)*(-math.expm1(-(exit_-entry)/decay_length))
    return decay_length,fraction


def likelihood_counts(background, required_significance, true_split=False):
    def evaluate(detector_counts):
        first = background+detector_counts*(2 if true_split else 1)
        second = background+detector_counts*(1 if true_split else 2)
        return 2*(first*math.log(first/second)-first+second)

    count = brentq(lambda x:evaluate(x)-required_significance**2,1e-9,1e6)
    return count*(2 if true_split else 1)


def amplitude_ratios(x):
    pole = 1/(1-x)
    return pole, .5+.5*pole


def notes(cms):
    points = cms["points"]
    benchmark_mass, split_coupling = 10.,2e-5
    tabulated = next(row for row in points if row["mass_gev"]==9.)
    neighbor = next(row for row in points if row["mass_gev"]==11.)
    rate_limit = float(np.exp(np.interp(np.log(10.),np.log([9.,11.]),
                                       np.log([tabulated["observed_limit_gev_inverse"],
                                               neighbor["observed_limit_gev_inverse"]]))))
    masses = [0.,.25,.5,.64]
    shape = [{"s_over_gap_squared":x, "amplitude_in_static_units_split_and_determinant":amplitude_ratios(x)}
             for x in masses]
    f_split = flight(.1,100.,split_coupling,480.,481.5)
    f_unified = flight(.1,100.,split_coupling/np.sqrt(2.),480.,481.5)
    return {
        "prior_ten_gev_benchmark": {
            "mass_gev":benchmark_mass,"matched_Born_Infeld_scale_gev":math.sqrt(benchmark_mass/split_coupling),
            "unit_flux_in_tesla":benchmark_mass/split_coupling/TESLA_IN_GEV2,
            "cms_observed_limit_local_log_interpolation":rate_limit,
            "single_parity_partial_widths_ev":[width(benchmark_mass,split_coupling)*1e9,
                                               width(benchmark_mass,split_coupling)*.5e9],
            "two_parity_prompt_yield_over_limit_split_and_determinant":
                [2*(split_coupling/rate_limit)**2,(split_coupling/rate_limit)**2]},
        "shape_in_same_helicity_channel":shape,
        "known_background_asimov_counts":[
            {"background":b,"significance":z,"signal_counts_if_determinant_true":likelihood_counts(b,z),
             "signal_counts_if_split_true":likelihood_counts(b,z,True)}
            for b in (0,10) for z in (3,5)],
        "max_relative_scale_uncertainty_alone_for_3sigma_log_rate":math.log(2)/12,
        "max_relative_scale_uncertainty_alone_for_5sigma_log_rate":math.log(2)/20,
        "flight_geometry_example":
            {"mass_gev":.1,"momentum_gev":100.,"source_distance_and_detector_length_m":[480.,1.5],
             "mean_length_and_decay_fraction_split":f_split,
             "mean_length_and_decay_fraction_determinant":f_unified,
             "determinant_over_split_yield_ratio":.5*f_unified[1]/f_split[1]}}


def add_intervals(data):
    for row in data["points"]:
        mass,limit = row["mass_gev"],row["observed_limit_gev_inverse"]
        row["conditional_95pct_split_only_exclusion_band_gev"] = prompt_interval(mass,limit)
        row["partial_width_at_own_exclusion_edge_ev"] = width(mass,limit/np.sqrt(2))*1e9
        if data["kind"]=="digitized vector path":
            momentum = (10.58**2-mass**2)/(2*10.58)
            row["mean_flight_at_band_edge_belle_center_of_mass_m"] = (
                HBAR_C*momentum/(mass*width(mass,limit/np.sqrt(2))))


def plot(results, path):
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size":11,"svg.hashsalt":"grut-photon-window"})
    fig,(left,right) = plt.subplots(1,2,figsize=(11.3,4.45),layout="constrained",
                                     gridspec_kw={"width_ratios":[1.32,1]})
    for exp,color,label in ((results["CMS"],"#922d4c","CMS PbPb, tabulated"),
                            (results["Belle_II"],"#12786f","Belle II, digitized")):
        groups = {}
        for row in exp["points"]:
            groups.setdefault(row.get("avoid_interpolation_across_region",0),[]).append(row)
        first = True
        for group in groups.values():
            x = [row["mass_gev"] for row in group]
            low,high = np.array([row["conditional_95pct_split_only_exclusion_band_gev"]
                                 for row in group]).T
            left.fill_between(x,low,high,color=color,alpha=.20,lw=0,label=label if first else None)
            left.plot(x,low,"o-",color=color,ms=2.8,lw=1)
            left.plot(x,high,color=color,lw=1)
            first = False
    left.set(xscale="log",yscale="log",xlabel=r"Vacuum gap $\Omega$ (GeV)",
             ylabel=r"Static scale $M_{\rm BI}=\sqrt{b_{\rm BI}}$ (GeV)",
             title="Conditional 95% exclusion bands")
    left.legend(frameon=False,loc="upper left")
    left.grid(True,which="major",alpha=.20)
    x = np.linspace(0.,.85,301)
    a,b = amplitude_ratios(x)
    right.plot(x,a,lw=2.1,color="#305785",label="Split law")
    right.plot(x,b,lw=2.1,color="#b6542f",label="Determinant")
    right.set(xlabel=r"$s/\Omega^2$",ylabel="Amplitude / matched static amplitude",
              title="Same-helicity vacuum scattering",ylim=(.85,7))
    right.legend(frameon=False,loc="upper left")
    right.grid(True,alpha=.20)
    fig.savefig(path,metadata={"Date":None})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cms-table",required=True,type=Path)
    parser.add_argument("--belle-paper",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--plot",type=Path)
    args = parser.parse_args()
    cms,belle = cms_points(args.cms_table),belle_points(args.belle_paper)
    for experiment in (cms,belle):
        add_intervals(experiment)
    result = {"CMS":cms,"Belle_II":belle,**notes(cms)}
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    if args.plot:
        plot(result,args.plot)


if __name__ == "__main__":
    main()
