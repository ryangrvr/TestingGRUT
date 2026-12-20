"""Exploratory higher-loading runs on the next 12 seeds in sequence."""
import argparse, tempfile, subprocess, json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from prepare import P,compile_tools,prepare,readout
from rest import collect

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=4)
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as path, ThreadPoolExecutor(a.jobs) as pool:
        tmp=Path(path)
        compile_tools(tmp,"rest")
        ref=prepare(tmp,4096,24)
        def one(i,m):
            line=subprocess.check_output(list(map(str,[tmp/"rest",tmp/f"g{i}",ref[i]["seed"],
                                                      P,m,0,16,0,100000000])),text=True)
            return readout(line,ref[i])
        jobs={m:[pool.submit(one,i,m) for i in range(12,24)] for m in range(9,15)}
        data={m:[t.result() for t in ts] for m,ts in jobs.items()}
        summary={m:collect(rows) for m,rows in data.items()}
        assert all(r["switches_accepted"]==0 for r in data[14])
        a.output.write_text(json.dumps(dict(reference=ref[12:],summary=summary,paths=data),
                                    indent=2,allow_nan=False)+"\n")
