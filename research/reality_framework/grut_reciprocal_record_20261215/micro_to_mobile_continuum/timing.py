"""Prospective two-time comparison on new, unselected extended growth histories."""
from pathlib import Path
import numpy as np
from statistics import median
import json,sys,argparse,subprocess,hashlib
from concurrent.futures import ProcessPoolExecutor
from rebuild import CC,compile_all,P,description,analyze,priced_readout
from prepare import SEED0
from network import Graph

def response(K,M,T,x,mode):
    n=T.shape[0]
    p=x;q=np.zeros_like(x)
    pair=[np.zeros(n),np.zeros(n)]
    first=4 if mode=="instantaneous" else 5
    for j in range(1,22):
        u=K@q
        v=M@p
        if mode=="instantaneous":
            v[-n:]=-(T@u[-n:])
            u[-n:]=0.
        if mode=="damped":u[-n:]+=p[-n:]
        p=-u/j;q=v/j
        for z,t in zip(pair,(.125,.25)):z+=q[-n:]*t**j
        if j<first:assert not np.any(q[-n:])
        if j==first:initial=q[-n:].copy()
        if j==17:low=np.array(pair)
    assert np.max(abs(low-np.array(pair)))<1.e-19
    return np.linalg.norm(pair,axis=1),initial*math_factor(first)
def math_factor(j):
    return 24 if j==4 else 120

def experiment(g):
    f=10/9;b=g.static(f)["b"];t=g.tangent(f,b);K,M=t.matrices(True)
    out={};ok=True;maxerr=0.
    for i in (1,2):
        limits={"inertial":(29,33),"damped":(29,33),"instantaneous":(14,17)}
        data={k:[] for k in limits}
        for phase in [0.,np.pi/2]:
            p=np.zeros(len(t.r)*3+g.e)
            p[:g.e]=g.impulse(1.,i,phase)
            p/=np.linalg.norm(p)
            predicted=t.T@(t.J.T@(t.F.T@(t.DB@p[:g.e])/f))
            for mode in data:
                y,actual=response(K,M,t.T,p,mode)
                maxerr=max(maxerr,np.linalg.norm(predicted-actual)/np.linalg.norm(predicted))
                data[mode].append(y)
        view={}
        for mode,values in data.items():
            u,v=np.sqrt(np.mean(np.square(values),axis=0))
            lo,hi=limits[mode]
            view[mode]=dict(early=u,later=v,ratio=v/u)
            ok=ok and lo<=v/u<=hi
        out[i]=view
    assert maxerr<1.e-11
    return dict(passed=bool(ok),readings=out,b=b,coefficient_check=maxerr)

def single(job):
    w,n,idx=job
    seed=SEED0+62837*idx;stem=str(w/f"s{seed}")
    fields=subprocess.check_output([str(w/"reference"),str(n),"1",str(seed),str(P),stem],text=True).split()
    path=Path(stem+"0.txt")
    ref=dict(seed=seed,stream_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
             counts=description(path,Path(stem)),prior_hops=sum(map(int,fields[16:19])))
    if ref["counts"][0]!=n:return dict(n=n,seed=seed,passed=False,reason="size")
    audit=analyze((path,ref),Path(stem+".rings"))
    runner=subprocess.run([str(w/"priced"),stem,str(seed),str(P),"10","0","16","0","100000000"],
                          check=True,capture_output=True,text=True)
    d=priced_readout(runner.stdout.splitlines(),ref)
    terminal=runner.stderr.strip().splitlines()[-1]
    ok=d["status"]=="complete" and terminal=="terminal"
    obs=experiment(Graph(w,seed)) if ok else dict(passed=False,reason=d["status"]+" "+terminal)
    cap=audit["all_short"]["max_routed_load"]
    return dict(n=n,seed=seed,digest=ref["stream_sha256"],terminal=terminal,reg_bound=cap,
                early=d["first_early_failure"],late=d["first_late_failure"],flips=d["switches_accepted"],
                peak_loss=d["max_loss_during_growth"],status=d["status"],
                growth_pass=bool(d['first_early_failure']<0 and d['first_late_failure']<0 and
                                 d['switches_accepted'] and d["status"]=="complete" and cap<=10),
                **obs)

if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("folder",type=Path)
    a.add_argument("--jobs",type=int,default=4);p=a.parse_args()
    w=p.folder.resolve();w.mkdir(exist_ok=True,parents=True);compile_all(w)
    cases=[(w,4096 if j<112 else 32768,j) for j in range(96,120)]
    with ProcessPoolExecutor(p.jobs) as pool:rows=list(pool.map(single,cases))
    out={}
    for n,gate in [(4096,15),(32768,7)]:
        r=[t for t in rows if t['n']==n]
        y=[f for f in r if "readings" in f]
        stats={}
        for mode in ("inertial","damped","instantaneous"):
            v=[f['readings'][i][mode]['ratio'] for f in y for i in (1,2)]
            stats[mode]=[min(v),median(v),max(v)] if v else []
        hits=sum(t["passed"] for t in r)
        out[n]=dict(total=len(r),measured=len(y),growth_pass=sum(t.get('growth_pass',False) for t in r),
                    timing_pass=hits,met=hits>=gate,stats=stats,rows=r)
        print(n,len(r),len(y),hits,stats,flush=True)
    (w/'timing.json').write_text(json.dumps(out,indent=1,allow_nan=False)+"\n")
