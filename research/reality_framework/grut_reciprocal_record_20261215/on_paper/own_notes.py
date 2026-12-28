"""Looked at after the score, for REAL_TIME.md section 8: how many ways to change a world cost almost nothing?    python own_notes.py     half a minute; writes own_notes.json"""
import sys,os,json
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['x','n'];import real_time as r,numpy as np
from multiprocessing import Pool
NEAR=(.03,.01,.003,.001)
def one(j):
    n,seed,real=j;o=r.cells(n,seed,r.REAL if real else r.EUC);u=np.random.default_rng(seed+7).normal(size=3);u/=np.linalg.norm(u);q=.02*np.append(u,.3);M,D,_=r.at(o,q,r.shapes(q,o['eta']));sc=np.max(abs(M),0)**-.5;U=np.linalg.svd(D/sc[:,None],full_matrices=True)[0][:,D.shape[1]:];w=np.linalg.eigvalsh(U.conj().T@(sc[:,None]*M*sc)@U);a=np.sort(abs(w))
    return dict(places=n,real=real,seed=seed,ways=len(w),below_zero=int((w<0).sum()),nearer_than=[int((a<t).sum()) for t in NEAR],seventh=float(a[6]))
if __name__=='__main__':
    with Pool(4) as p:A=p.map(one,[(n,s,e) for n in(48,32,16) for e in(True,False) for s in range(720,728)],chunksize=1)
    R={f"{'real time' if e else 'time like space'}, {n} places":dict(ways=float(np.mean([a['ways'] for a in g])),below_zero=sorted(a['below_zero'] for a in g),beyond_the_six_waves_nearer_than={str(t):float(np.mean([a['nearer_than'][i]-6 for a in g])) for i,t in enumerate(NEAR)},smallest_seventh=min(a['seventh'] for a in g)) for e in(True,False) for n in(16,32,48) for g in[[a for a in A if a['places']==n and a['real']==e]]}
    json.dump(R,open(f'{HERE}/own_notes.json','w'),indent=1)
    for k,v in R.items():print(k,v)
