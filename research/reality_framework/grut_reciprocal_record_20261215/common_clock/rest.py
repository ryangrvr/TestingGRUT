"""Run the common clock at zero field. No integration step or batch timestamps."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import tempfile
import subprocess
from pathlib import Path
from statistics import median
import json
from prepare import P,compile_tools,prepare,readout

ARMS={
    # M, independent counterfactual, signed magnitude storage, outage, time budget
    "fixed_9":(9,0,16,0,100000000), "fixed_6":(6,0,16,0,100000000),
    "fixed_3":(3,0,16,0,100000000), "independent_9":(9,1,16,0,100000000),
    "half_service":(9,0,16,.5,100000000),"short_word":(9,0,4,0,100000000),
    "service_stopped":(9,0,16,1,5000),
}
def collect(rows):
    complete=[r for r in rows if r["status"]=="complete"]
    return dict(all_paths=len(rows),complete=len(complete),
       failed_during_growth=sum(r['first_early_failure']>=0 for r in rows),
       failed_after_completion=sum(r['first_late_failure']>=0 for r in complete),
       joint_pass=sum(r['first_late_failure']<0 and r['first_early_failure']<0 for r in complete),
       medians={k:median(r[k] for r in rows) for k in rows[0] if k!="status"})

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--jobs",type=int,default=4)
    opts=p.parse_args()
    with tempfile.TemporaryDirectory() as path, ThreadPoolExecutor(opts.jobs) as pool:
        tmp=Path(path)
        compile_tools(tmp,"rest")
        ref=prepare(tmp,4096,12)
        def one(i,params):
            s=subprocess.check_output([str(tmp/"rest"),str(tmp/f"g{i}"),str(ref[i]["seed"]),
                           str(P),*map(str,params)],text=True)
            return readout(s,ref[i])
        jobs={arm:[pool.submit(one,i,params) for i in range(12)] for arm,params in ARMS.items()}
        data={arm:[t.result() for t in tasks] for arm,tasks in jobs.items()}
        summary={arm:collect(rows) for arm,rows in data.items()}
        assert all(r["pending"]>0 for a in ("short_word","service_stopped") for r in data[a])
        opts.output.write_text(json.dumps(dict(arms=ARMS,reference=ref,summary=summary,paths=data),
                                    indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
