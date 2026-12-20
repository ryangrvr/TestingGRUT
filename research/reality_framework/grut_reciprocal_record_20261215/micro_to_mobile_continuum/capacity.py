"""Post-test diagnostic of the deliberately conservative route reservation bound."""
from pathlib import Path
import numpy as np
import json,sys
from network import Graph
base=Path(__file__).resolve().parent
def test(g):
    p=g.C[g.f:]
    load=np.asarray(abs(p).sum(axis=0)).ravel()
    e,f,l,r,_=g.tiles.T
    eligible=np.maximum(g.marks[e],g.marks[f])<=8
    gross=load[r]+load[e]+load[f]
    # Net regulated circulations are a diagnostic only. Actual separate
    # transmissions need not be combinable.
    net=np.asarray(abs(p[:,r]-p[:,e]+p[:,f]).sum(axis=0)).ravel()
    high=[]
    for j in np.where(gross>10)[0]:
        high.append(dict(tile=int(j),marks=[int(g.marks[e[j]]),int(g.marks[f[j]])],
                         gross=int(gross[j]),net=int(net[j]),eligible=bool(eligible[j])))
    return dict(seed=g.seed,N=g.n,original=int(max(load)),all_switches=int(max(max(load),max(gross))),
                hard_allowed=int(max(max(load),np.max(gross[eligible],initial=0))),
                signed_all=int(max(max(load),max(net))),exceptions=high)
if __name__=='__main__':
    original,held,fresh=map(Path,sys.argv[1:4])
    groupA=json.loads((original/"audit.json").read_text())['paths']
    groupB=json.loads((base/"holdout.json").read_text())
    groupC=json.loads((fresh/"timing.json").read_text())
    cases=[(original,r['seed']) for r in groupA]+[(held,r['seed']) for v in groupB.values() for r in v["values"]]
    cases+=[(fresh,r['seed']) for v in groupC.values() for r in v["rows"] if 'readings' in r]
    assert len(set(seed for path,seed in cases))==96
    rows=[test(Graph(path,seed)) for path,seed in cases]
    print([max(w[k] for w in rows) for k in ('original','all_switches','hard_allowed','signed_all')])
    print([r for r in rows if r["exceptions"]])
    (fresh/'capacity.json').write_text(json.dumps(rows,indent=1)+"\n")
