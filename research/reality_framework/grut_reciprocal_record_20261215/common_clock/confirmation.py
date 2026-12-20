"""Frozen new-seed check for M=10 against M=9. See CONFIRMATION.md."""
import argparse,tempfile,subprocess,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from prepare import P,compile_tools,prepare,readout
from rest import collect

def passes(r):
    return (r["status"]=="complete" and r["first_early_failure"]<0 and
            r["first_late_failure"]<0 and r["switches_accepted"]>0)

def analyze(tmp,n,count,start,minimum,pool):
    ref=prepare(tmp,n,count,start)
    def one(i,m):
        line=subprocess.check_output(list(map(str,[tmp/"rest",tmp/f"g{i}",ref[i]["seed"],
                                                  P,m,0,16,0,100000000])),text=True)
        return readout(line,ref[i])
    jobs={m:[pool.submit(one,i,m) for i in range(count)] for m in [9,10]}
    rows={m:[t.result() for t in jobs[m]] for m in jobs}
    summary={m:dict(**collect(d),live_pass=sum(map(passes,d)),
                    flips=sum(r["switches_accepted"] for r in d)) for m,d in rows.items()}
    x,y=[summary[m]["live_pass"] for m in jobs]
    return dict(reference=ref,minimum=minimum,passed=y>=minimum and y>x,summary=summary,paths=rows)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=4)
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as path, ThreadPoolExecutor(a.jobs) as pool:
        tmp=Path(path)
        compile_tools(tmp,"rest")
        results={n:analyze(tmp,n,count,start,minimum,pool)
                 for n,count,start,minimum in [(4096,64,24,58),(32768,8,88,7)]}
        a.output.write_text(json.dumps(results,indent=1,allow_nan=False)+"\n")
