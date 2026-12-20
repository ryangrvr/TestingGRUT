"""Fresh test of the density response on every other successful completed support."""
from pathlib import Path
import numpy as np
import json,argparse
from concurrent.futures import ProcessPoolExecutor
from network import Graph
from checks import monitor
from rebuild import CC,one,compile_all
from statistics import median

def test(job):
    w,n,t,_=job
    r=one(job)
    res=dict(n=n,seed=r['seed'],sha256=r['stream'],terminal=r['terminal'])
    if r['terminal']:return dict(**res,passed=False)
    g=Graph(w,t["seed"])
    static=g.static(10/9)
    h=g.tangent(10/9,static['b'])
    d=monitor(g,h);ry=d['ratio_one']
    return dict(**res,b=static['b'],ratio=ry,passed=bool(10<=ry<=15),early=d['ratio_fifth'],
                y=d['pulses'][0]['at_one_rms'],z=d['pulses'][1]['at_one_rms'],
                y_moment=d['pulses'][0]['ninth_mean'],z_moment=d['pulses'][1]['ninth_mean'])

if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("folder",type=Path)
    a.add_argument("--jobs",type=int,default=4);p=a.parse_args()
    w=p.folder.resolve();w.mkdir(exist_ok=True,parents=True);compile_all(w)
    groups=json.loads((CC/"completion.json").read_text())["growth"]
    references=json.loads((CC/"confirmation.json").read_text())
    jobs=[]
    for n,g in groups.items():
        survivors=[(w,n,t,ref) for t,ref in zip(g['paths'],references[n]['reference'],strict=True) if t["live_success"]]
        jobs.extend(survivors[1:])
    assert len(jobs)==63
    out={}
    with ProcessPoolExecutor(p.jobs) as pool:values=list(pool.map(test,jobs))
    for n,count,required in [('4096',57,52),('32768',6,5)]:
        items=[t for t in values if t['n']==n]
        assert len(items)==count
        seen=[t for t in items if 'ratio' in t]
        passed=sum(t["passed"] for t in items)
        all_y_larger=len(seen)==count and all(t['y']>t['z'] for t in items)
        stats={k:dict(min=min(t[k] for t in seen),median=median(t[k] for t in seen),max=max(t[k] for t in seen))
               for k in ['y','z','ratio','early','y_moment','z_moment','b']}
        out[n]=dict(count=count,measured=len(seen),in_band=passed,required=required,all_y_larger=all_y_larger,
                    passed=passed>=required and all_y_larger,stats=stats,values=items)
        print(n,passed,all_y_larger,stats["ratio"],flush=True)
    (w/'holdout.json').write_text(json.dumps(out,indent=1,allow_nan=False)+"\n")
