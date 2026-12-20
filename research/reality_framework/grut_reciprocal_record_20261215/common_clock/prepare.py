"""Compile the clock and check its reference against the preceding archive."""
from pathlib import Path
import json
import hashlib
import subprocess
import numpy as np

HERE=Path(__file__).resolve().parent
PARENT=HERE.parent/"routed_metric"
CALIBRATION=HERE.parent/"torsion_stitching_retention"/"tombstone_stitching_results.json"
P=json.loads(CALIBRATION.read_text())["one_attempt_rates_by_local_rank"][2]
SEED0=18953+16*719+3*5393
LABELS=("status records links faces switches end completed last_birth longest_birth_interval "
        "hops detours service_trials ballots handoff_hops max_pending pending max_word interruptions "
        "switches_accepted before_completion after_completion max_loss_during_growth first_early_failure "
        "max_loss_after_completion first_late_failure peak_lost_after final_lost completed_hops").split()


def compile_tools(tmp,kind):
    def compile_one(path,name):
        subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-I",str(tmp),
                        str(path),"-o",str(tmp/name)],check=True)
    source=PARENT/"grow.cpp"
    (tmp/"ports.hpp").write_text(source.read_text().split("class Network {")[0])
    compile_one(source,"reference")
    compile_one(HERE/(kind+".cpp"),kind)


def description(stream,filename):
    """Schedule each potential face exactly at its last accepted bond."""
    data=np.loadtxt(stream,dtype=int,ndmin=2).tolist()
    N=1+max(max(v,w) for v,p,w,y in data)
    ports=[[-1]*6 for _ in range(N)]
    depth=[-1]*N
    depth[0]=0
    occupied=set()
    edges,faces,tiles=[],[],[]
    for i,(v,p,w,y) in enumerate(data):
        assert depth[v]>=0
        if depth[w]<0:depth[w]=depth[v]+1
        a,b=(w,v) if p%2 else (v,w)
        axis=p//2
        assert ports[a][2*axis]==ports[b][2*axis+1]==-1
        ports[a][2*axis]=ports[b][2*axis+1]=i
        edges.append((a,b,axis,y,i+1))
        for r in range(6):
            if r//2==axis:continue
            l,h=ports[a][r],ports[b][r]
            if min(l,h)<0:continue
            c,d=edges[l][1-r%2],edges[h][1-r%2]
            across=ports[c][2*axis]
            if across<0 or edges[across][1]!=d:continue
            f=(across,i,l,h) if r%2 else (i,across,l,h)
            faces.append(f)
            corners={a,b,c,d}
            if corners.isdisjoint(occupied):
                assert len(corners)==4
                occupied.update(corners)
                tiles.append((*f,i+1))
    assert len(set(tuple(sorted(f)) for f in faces))==len(faces)
    tile={e:i for i,g in enumerate(tiles) for e in g[:2]}
    with filename.open("w") as out:
        print(N,len(edges),len(tiles),len(faces),file=out)
        print(*depth,file=out)
        for row in edges+tiles:print(*row,file=out)
        for f in faces:
            ids=sorted({tile[e] for e in f if e in tile})
            assert len(ids)<=2
            print(max(f)+1,*(ids+[-1,-1])[:2],*f,file=out)
    return N,len(edges),len(faces),len(tiles)


def prepare(tmp,N,count,offset=0):
    old=json.loads((PARENT/"results.json").read_text())
    prefix=str(tmp/"accepted")
    raw=subprocess.check_output([str(tmp/"reference"),str(N),str(count),str(SEED0+offset*62837),
                                 str(P),prefix],text=True)
    reference=[]
    for i,row in enumerate(raw.splitlines()):
        values=row.split()
        stream=tmp/f"accepted{i}.txt"
        digest=hashlib.sha256(stream.read_bytes()).hexdigest()
        if offset==0 and N==4096 and i<len(old["coupled"]):assert digest==old["coupled"][i]["geometry"]["receipt_stream_sha256"]
        numbers=description(stream,tmp/f"g{i}")
        assert numbers[0]==int(values[1])==int(values[2])
        reference.append(dict(seed=SEED0+62837*(i+offset),counts=numbers,stream_sha256=digest,
                              prior_hops=sum(map(int,values[16:19]))))
    return reference


def readout(line,reference):
    d={}
    for k,val in zip(LABELS,line.split(),strict=True):
        d[k]=val if k=="status" else float(val) if "." in val or "e" in val else int(val)
    if d["status"]=="complete":
        assert d["completed_hops"]==d["hops"]==reference["prior_hops"]+d["handoff_hops"]
        assert d["service_trials"]+d["ballots"]==d["completed"]
        assert tuple(d[k] for k in LABELS[1:5])==tuple(reference["counts"])
    return d
