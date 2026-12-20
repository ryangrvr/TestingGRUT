"""Run the coupled 64-site experiment and two clamped comparisons."""
import argparse, hashlib, json, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from prepare import P,compile_tools,prepare,readout

LABELS=("injected finish new_bonds live_jumps initial_energy growth_work switch_work "
        "absolute_switch_work max_relative_energy_residual max_gauss max_naive_gauss "
        "peak_nonuniform_shear_rms peak_record").split()


def solve(tmp,j,m,seed,ref):
    run=tmp/f"trial{j}_{m}"
    def one(mode,steps,repeat=True):
        target=tmp/f"{run.name}_{mode}_{steps}" if repeat else run
        raw=subprocess.check_output(list(map(str,[tmp/"live",tmp/f"g{j}",seed,P,m,mode,
                                            steps,int(repeat),target,run])),text=True).splitlines()
        data=dict(zip(LABELS,map(float,raw[-1].split()),strict=True))
        vec=np.fromfile(str(target)+".bin")
        assert vec.shape==(384,) and np.all(np.isfinite(vec))
        assert data["max_gauss"]<1e-10 and data["finish"]>data["injected"]
        return data,vec,raw
    normal,original,raw=one(0,128,False)
    clock=readout(raw[1],ref)
    assert normal["finish"]==clock["end"]
    details=dict(seed=seed,M=m,clock=clock,force_error=float(raw[0]),
                 event_sha256=hashlib.sha256(Path(str(run)+".log").read_bytes()).hexdigest(),
                 live=normal)
    for name,mode,steps in [("flat_shear",1,128),("fixed_record",2,128),("coarse",0,64),("fine",0,256)]:
        d,state,_=one(mode,steps)
        d["relative_endpoint_difference"]=float(np.linalg.norm(original-state)/np.linalg.norm(state))
        assert d["live_jumps"]==normal["live_jumps"]
        details[name]=d
    return details


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as path, ThreadPoolExecutor(a.jobs) as pool:
        tmp=Path(path)
        compile_tools(tmp,"live")
        ref=prepare(tmp,64,6)
        jobs=[pool.submit(solve,tmp,j,m,row["seed"],row) for j,row in enumerate(ref) for m in (3,6,9)]
        data=[]
        for task in jobs:
            d=task.result()
            data.append(d)
            print(d["seed"],d["M"],d["live"]["live_jumps"],d["fine"]["relative_endpoint_difference"],flush=True)
        a.output.write_text(json.dumps(dict(reference=ref,paths=data),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
