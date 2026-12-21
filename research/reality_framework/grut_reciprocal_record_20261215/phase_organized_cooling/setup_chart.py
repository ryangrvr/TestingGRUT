"""Restrict renewal to the full depth-21 core. Keep the full cloud of exterior sites."""
import sys,subprocess,json,shutil
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
parent=here.parent/'collective_backreaction'
sys.path.insert(0,str(parent))
from chart_inputs import depth,dump,graph,paths
from cluster import load
def prepare(p,w,i=169):
    folder=p/f'chart{i}'
    n,b,e,M=map(int,(folder/'size').read_text().split())
    edges=np.fromfile(folder/'edges',np.int32).reshape(-1,3)
    d=depth(*edges[:,:2].T,n).astype(np.int32)
    core=np.minimum(*d[edges[b:,:2]].T)>=21
    perm=np.r_[np.arange(b),b+np.flatnonzero(~core),b+np.flatnonzero(core)]
    f=w/'core';f.mkdir(parents=True,exist_ok=True)
    E=edges[perm];E.tofile(f/'edges');perm.astype(np.int32).tofile(f/'order')
    h=np.fromfile(folder/'host',np.int32)
    l=np.fromfile(folder/'length',np.int32)
    h=h[np.repeat(core,l-1)];h.tofile(f/'host')
    l[core].tofile(f/'length')
    t=np.fromfile(folder/'times').reshape(-1,4)[core];t.tofile(f/'times')
    d.tofile(f/'depth')
    rng=np.random.default_rng(617488)
    signs=rng.choice([-1.,1.],size=n);signs.tofile(f/'signs')
    for a in ('points','bell','ref'):shutil.copy(folder/a,f/a)
    (f/'size').write_text(f'{n} {e-core.sum()} {e} {len(h)}\n')
    amp=np.loadtxt(p/f'slotslive{i}_256.log',max_rows=1)[2]
    (f/'drive').write_text(str(amp)+'\n')
    assert np.all(np.sum(E[e-core.sum():,:2]>=0,axis=1)==2)
    if i==169:assert d.max()==32 and (d>=21).sum()==3552 and core.sum()==1505
    info=dict(sites=n,raw=b,total_edges=e,core_sites=sum(d>=21),core_pilots=sum(core),
              neighboring_pairs=int(sum(np.minimum(*d[edges[:,:2]].T)>=21)),
              stages=len(h),external_stages=sum(d[h]<21),depths=np.bincount(d),
              settings=np.unique(t[:,0],return_counts=True)[0],counts=np.unique(t[:,0],return_counts=True)[1],
              amplitude=amp,seed=617488,initial=sum(d>=21)/2)
    dump(w/'chart.json',info)
    print(info)
if __name__=='__main__':
    prepare(*map(lambda v:Path(v).resolve(),sys.argv[1:]))
