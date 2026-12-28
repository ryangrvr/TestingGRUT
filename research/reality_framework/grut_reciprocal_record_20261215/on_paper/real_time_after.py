"""Looked at after the score, for REAL_TIME.md section 7: the worlds with odd readings.    python real_time_after.py     a minute; writes real_time_after.json"""
import sys,os,json
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['x','n'];import real_time as r,numpy as np
from multiprocessing import Pool
A=json.load(open(f'{HERE}/real_time_runs.json'))
def again(j):# the same world, the same direction, longer waves
    arm,n,seed=j;o=r.cells(n,seed,r.REAL);rng=np.random.default_rng(seed+10**6);o=r.only_size(o) if arm=='size only' else o;u=rng.normal(size=3);u/=np.linalg.norm(u);return dict(world=j,speed_off_light={str(k):max(r.light(o,u,k)) for k in(.05,.035,.025,.0175,.0125,.00625)})
def own(j):# notes of its own: at rest in space, how many times does the answer to a push blow up as the wave gets longer
    n,seed,eta=j;o=r.cells(n,seed,r.REAL if eta else r.EUC);u=np.random.default_rng(seed+7).normal(size=3);u/=np.linalg.norm(u);K=np.geomspace(.01,.3,24);E=np.array([r.look(o,k*np.append(u,0))[0]/k**2 for k in K]);return dict(real=eta,places=n,seed=seed,spikes_at=[round(float(k),3) for k,e in zip(K,E) if e>10*np.median(E)])
if __name__=='__main__':
    W=[r for r in A if r['arm']!='uneven steps'];bad=[(q['arm'],q['places'],q['seed'],q['full'],q['checks']) for q in W if not(q['full']<1e-9 and q['checks']['still']<1e-6 and q['checks']['miss']<1e-2)];w=sorted([q for q in W if (q['arm'],q['places'],q['seed']) not in [b[:3] for b in bad]],key=lambda q:-max(q['light']))[:4]
    with Pool(4) as p:B=p.map(again,[(q['arm'],q['places'],q['seed']) for q in w],chunksize=1);C=p.map(own,[(n,s,e) for e in(True,False) for n in(16,40) for s in range(700,712)],chunksize=1)
    R=dict(worlds_that_failed_the_checks=bad,worst_speeds=B,all_speeds=sorted([(max(q['light']),q['arm'],q['places'],q['seed']) for q in W])[-6:],spikes={f"{'real time' if e else 'time like space'}, {n} places":dict(worlds=12,with_spikes=sum(bool(c['spikes_at']) for c in C if c['real']==e and c['places']==n),longest=min([k for c in C if c['real']==e and c['places']==n for k in c['spikes_at']],default=None)) for e in(True,False) for n in(16,40)})
    json.dump(R,open(f'{HERE}/real_time_after.json','w'),indent=1);print(json.dumps(R))
