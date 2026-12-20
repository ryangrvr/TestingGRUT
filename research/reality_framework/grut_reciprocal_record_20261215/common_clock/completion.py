"""Diagnostic continuation. Price the extra routes, then test the augmented field.
This reuses the previous seeds and is outside the prospective counts.
"""
import argparse, json, subprocess, tempfile, hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import median
import numpy as np
from prepare import P,HERE,compile_tools,prepare,readout
from live import LABELS
from loops import analyze
from confirmation import passes

def priced_readout(lines,ref):
    more,rings,peak=map(int,lines[0].split())
    d=readout(lines[1],dict(ref,prior_hops=ref["prior_hops"]+more))
    return dict(**d,additional_hops=more,rings=rings,peak_search_queue=peak)

def waves(tmp,i,ref,m):
    run=tmp/f"r{i}_{m}"
    def one(mode,steps,replay=True):
        path=tmp/f"{run.name}_{mode}_{steps}" if replay else run
        raw=subprocess.check_output(list(map(str,[tmp/"repair",tmp/f"g{i}",ref["seed"],P,m,mode,
                                              steps,int(replay),path,run])),text=True).splitlines()
        data=dict(zip(LABELS,map(float,raw[-1].split()),strict=True))
        vec=np.fromfile(str(path)+".bin")
        assert len(vec)==384 and np.all(np.isfinite(vec)) and data['max_gauss']<1e-10
        return raw,data,vec
    lines,d,v=one(0,128,False)
    c=priced_readout(lines[1:3],ref)
    assert c["end"]==d["finish"]
    result=dict(seed=ref["seed"],M=m,clock=c,force_error=float(lines[0]),live=d,
                event_sha256=hashlib.sha256(Path(str(run)+".log").read_bytes()).hexdigest())
    for name,mode,h in [("square_only",3,128),("fine",0,256)]:
        _,r,y=one(mode,h)
        assert r["live_jumps"]==d["live_jumps"]
        result[name]=dict(**r,relative_endpoint_difference=float(np.linalg.norm(v-y)/np.linalg.norm(y)))
    return result

def write_rings(tmp,refs):
    return [analyze((tmp/f"accepted{i}.txt",ref),tmp/f"g{i}.rings") for i,ref in enumerate(refs)]

def run(tmp,pool):
    compile_tools(tmp,"priced")
    compile_tools(tmp,"repair")
    # Score the response with the original six small seeds.
    ref=prepare(tmp,64,6)
    info=write_rings(tmp,ref)
    tasks=[pool.submit(waves,tmp,i,r,m) for i,r in enumerate(ref) for m in [3,10]]
    result=dict(small_supports=info,fields=[j.result() for j in tasks],growth={})
    print("small fields complete",flush=True)
    # Charge the same algorithm for the ten-carrier samples on both large sizes.
    confirmed=json.loads((HERE/"confirmation.json").read_text())
    stored=json.loads((HERE/"loops.json").read_text())
    for n,start in [(4096,24),(32768,88)]:
        prior=confirmed[str(n)]
        records=prepare(tmp,n,len(prior["reference"]),start)
        assert all(a["stream_sha256"]==b["stream_sha256"] for a,b in zip(records,prior["reference"],strict=True))
        details=write_rings(tmp,records)
        def price(i):
            r=records[i]
            lines=subprocess.check_output(list(map(str,[tmp/"priced",tmp/f"g{i}",r["seed"],P,10,0,16,0,100000000])),text=True).splitlines()
            d=priced_readout(lines,r)
            demand=details[i]["all_short"]["max_routed_load"]
            assert demand==stored[str(n)]["paths"][i]["all_short"]["max_routed_load"]
            d.update(seed=r['seed'],load_bound=demand,live_success=passes(d) and demand<=10)
            return d
        rows=list(pool.map(price,range(len(records))))
        result['growth'][n]=dict(paths=rows,total=len(rows),live_pass=sum(r['live_success'] for r in rows),
             medians={k:median(d[k] for d in rows) for k in ("completed","additional_hops","switches_accepted",
                                                         "peak_search_queue","rings","load_bound")})
        print(n,result['growth'][n]["live_pass"],flush=True)
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=4)
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as path, ThreadPoolExecutor(a.jobs) as pool:
        a.output.write_text(json.dumps(run(Path(path),pool),indent=1,allow_nan=False)+"\n")
