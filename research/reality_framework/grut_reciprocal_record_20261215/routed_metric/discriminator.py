"""Conditional test on isolated, initially unloaded, freshly prepared motifs."""
import json
import math
from pathlib import Path
import numpy as np
from scipy.stats import binom

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/"torsion_stitching_retention"/"tombstone_stitching_results.json"


def trial(p):
    y=np.arange(5,19)
    weight=binom.pmf(y,18,p)
    weight/=weight.sum()
    n=np.arange(10,37)
    fixed=np.convolve(weight,weight)
    opening=2.**(-n)
    factor=float(fixed@opening)
    variable=fixed*opening/factor
    paid=math.exp(-2)*factor
    # Both arms have the same marginal opening rate, even before conditioning.
    assert abs(fixed@(opening*math.exp(-2))-paid)<1e-15
    a=b=np.array([1.])
    for m in range(1,101):
        a=np.convolve(a,fixed)
        b=np.convolve(b,variable)
        # Declare independently stored approvals if the sum is at most S.
        # Test all deterministic thresholds in the sufficient statistic.
        false_alarm=np.cumsum(a)
        missed=np.r_[np.cumsum(b[::-1])[::-1][1:],0.]
        i=int(np.argmin(np.maximum(false_alarm,missed)))
        if max(false_alarm[i],missed[i])<=.01:
            break
    else:
        raise AssertionError("threshold search exhausted")
    return {"p":p,"price_matching_mean":-math.log(factor),
            "mean_probability_per_attempt":paid,
            "mean_total_approvals_fixed":float(n@fixed),
            "mean_total_approvals_independent":float(n@variable),
            "single_success_tv":float(.5*np.sum(abs(fixed-variable))),
            "successful_independent_preparations":m,
            "maximum_approval_sum_for_variable_law":10*m+i,
            "false_alarm":float(false_alarm[i]),"missed":float(missed[i]),
            "mean_fresh_attempts":m/paid,
            "approval_counts":n.tolist(),"conditional_fixed":fixed.tolist(),
            "conditional_independent":variable.tolist()}


def balanced(p):
    # Equal fresh attempts on the minimum-approval pair and the half-filled
    # pair. No price calibration enters the conditional null.
    low=math.exp(-2.)/2**10
    high=math.exp(-2.)/2**18
    p_low=low/(low+high)
    m=11
    threshold=10
    # Independent direct enumeration for both one-sided errors.
    def prob(q,k):
        return math.comb(m,k)*q**k*(1-q)**(m-k)
    alpha=sum(prob(.5,k) for k in range(threshold,m+1))
    beta=sum(prob(p_low,k) for k in range(threshold))
    assert abs(alpha-binom.sf(threshold-1,m,.5))<1e-12
    assert abs(beta-binom.cdf(threshold-1,m,p_low))<1e-12
    result={"lower_pair":[5,5],"upper_pair":[9,9],"accepted":m,
             "min_lower_pair":threshold,"low_given_switch_variable":p_low,
             "low_given_switch_constant":.5,
             "false_alarm":alpha,"missed":beta,
             "mean_preselected_attempts_variable":m*2/(low+high),
             "mean_preselected_attempts_matched":m/trial(p)["mean_probability_per_attempt"]}
    # Conditional success counts against an independently seeded simulation.
    rng=np.random.default_rng(2026121907)
    count=200000
    result["conditional_draws_per_arm"]=count
    result["simulated_false_alarm"]=float(np.mean(rng.binomial(m,.5,count)>=threshold))
    result["simulated_miss"]=float(np.mean(rng.binomial(m,p_low,count)<threshold))
    # Also test the unconditioned attempt stream, including all rejections.
    for label,constant in (("variable",None),("matched",trial(p)["mean_probability_per_attempt"])):
        trials=128
        samples=0
        hit_low=[]
        while len(hit_low)<trials*m:
            cohort=rng.random(262144)<.5
            accepted=rng.random(262144)<(np.where(cohort,low,high) if constant is None else constant)
            keep=np.flatnonzero(accepted)[:trials*m-len(hit_low)]
            hit_low.extend(cohort[keep])
            samples+=int(keep[-1]+1) if len(hit_low)==trials*m else len(cohort)
        hits=np.asarray(hit_low).reshape(trials,m).sum(axis=1)
        result[label+"_fresh_stream"]={"groups":trials,"attempts":samples,
             "low_count":int(hits.sum()),"variable_calls":int(sum(hits>=threshold))}
    return result


if __name__=="__main__":
    previous=json.loads(SOURCE.read_text())
    p=previous["one_attempt_rates_by_local_rank"][2]
    lo,hi=previous["full_statistical_allowance_one_attempt"]["3"]
    print(json.dumps({"balanced":balanced(p),"central":trial(p),"low_recalibrated":trial(lo),
                      "high_recalibrated":trial(hi)},indent=2,allow_nan=False))
