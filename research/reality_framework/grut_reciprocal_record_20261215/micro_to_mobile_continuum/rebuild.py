"""Replay the seven early failures and both spectrum charts, with read-only observers."""
from pathlib import Path
import sys,subprocess,shutil,argparse,json,hashlib
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parent
CC=ROOT.parent/"common_clock"
sys.path.insert(0,str(CC))
from prepare import P,PARENT,description
from completion import priced_readout
from loops import analyze

def compile_all(folder):
    for f in ["support.hpp","rest.cpp","priced.cpp","route.hpp","repair.hpp"]:
        shutil.copy(CC/f,folder/f)
    shutil.copy(ROOT/"trace.hpp",folder/"trace.hpp")
    s=(CC/"clock.hpp").read_text()
    for old,new in [
        ("    void score()", '#include "trace.hpp"\n    void score()'),
        ("++landings;","++traffic[j];++landings;"),
        ("g.toggle(i);","g.toggle(i);observe(i);"),
        ("g.audit();","g.audit();report();")]:
        assert s.count(old)==1
        s=s.replace(old,new)
    (folder/"clock.hpp").write_text(s)
    src=PARENT/"grow.cpp"
    (folder/"ports.hpp").write_text(src.read_text().split("class Network {")[0])
    for f,name in [(src,"reference"),(folder/"priced.cpp","priced")]:
        subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off",str(f),"-o",str(folder/name)],check=True)

KEYS="time records faces damaged tile marks1 marks2 uses1 uses2 eligible strictly_lighter tied active tiles M event".split()
def one(job):
    folder,n,row,ref=job
    seed=row["seed"];assert ref['seed']==seed
    stem=str(folder/f"s{seed}")
    subprocess.run([str(folder/"reference"),n,"1",str(seed),str(P),stem],check=True,stdout=subprocess.DEVNULL)
    stream=Path(stem+"0.txt")
    assert hashlib.sha256(stream.read_bytes()).hexdigest()==ref["stream_sha256"]
    assert list(description(stream,Path(stem)))==ref["counts"]
    support=analyze((stream,ref),Path(stem+".rings"))
    log=subprocess.run([str(folder/"priced"),stem,str(seed),str(P),"10","0","16","0","100000000"],
                       check=True,capture_output=True,text=True)
    regenerated=priced_readout(log.stdout.splitlines(),ref)
    assert all(row[k]==v for k,v in regenerated.items())
    assert support["all_short"]["max_routed_load"]==row["load_bound"]
    report=dict(seed=seed,N=int(n),stream=ref["stream_sha256"],matched=len(regenerated),
                max_loss=row["max_loss_during_growth"],end_loss=row["final_lost"],status=row["status"])
    for line in log.stderr.splitlines():
        tag,*values=line.split()
        if tag=="hit":
            d=dict(zip(KEYS,[float(values[0])]+list(map(int,values[1:])),strict=True))
            assert abs(d['time']-row['first_early_failure'])<1.e-7
            d["traffic_percentile_midrank"]=100*(d["strictly_lighter"]+.5*d["tied"])/d["eligible"]
            report[tag]=d
        elif tag=="restored":
            report["duration"]=float(values[0])-report["hit"]["time"]
            report["after_restoration_lost"]=int(values[2])
        else:
            assert tag=="terminal"
            report[tag]=list(map(int,values))
    assert ('hit' in report)==(not row["live_success"])
    if not row["live_success"]:assert 'duration' in report
    return report

def main():
    p=argparse.ArgumentParser()
    p.add_argument("folder",type=Path)
    p.add_argument("--jobs",type=int,default=4)
    a=p.parse_args();w=a.folder.resolve()
    w.mkdir(parents=True,exist_ok=True)
    compile_all(w)
    groups=json.loads((CC/"completion.json").read_text())["growth"]
    refs=json.loads((CC/"confirmation.json").read_text())
    jobs=[];selected={}
    for n,g in groups.items():
        for row,ref in zip(g["paths"],refs[n]["reference"],strict=True):
            if row["live_success"]:
                if n in selected:continue
                selected[n]=row["seed"]
            jobs.append((w,n,row,ref))
    with ProcessPoolExecutor(a.jobs) as pool:rows=list(pool.map(one,jobs))
    assert len(rows)==9 and all(not r["terminal"] for r in rows if r["seed"] in selected.values())
    (w/"audit.json").write_text(json.dumps(dict(selected=selected,paths=rows),indent=2)+"\n")
if __name__=="__main__":main()
