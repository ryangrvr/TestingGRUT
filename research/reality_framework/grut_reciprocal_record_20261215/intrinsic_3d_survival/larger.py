"""Written after the scored run, to explore why the distance reading failed. Not a gate.
python larger.py scored_scratch run | read     four more runs of the one-way arm at 64,000 cells, then the growth of cell counts with distance at every size"""
import sys,os,json,subprocess
import numpy as np
from concurrent.futures import ThreadPoolExecutor as Pool
MODE=sys.argv[2];sys.argv[2]='none'
import space
OUT=space.OUT
J=[(f'one3_1_64000_{s}',dict(layered=1,T=40,src=6,steps=300,target=64000,ka=1,kb=0,kc=1.17,sweeps=5000,warm=7000,every=100,pack=p,packed=900,seed=s)) for s,p in((27123401,9),(27123402,9),(27123403,14),(27123404,14))]
def go(j):
    with open(f'{OUT}/{j[0]}.jsonl','w') as o:return subprocess.run([f'{OUT}/cells3']+[f'{a}={b}' for a,b in j[1].items()],stdout=o).returncode
def count(rows):# cells within each distance of a cell next to the fullest moment
    h=np.zeros(200)
    for x in rows:h[:len(x['cball'])]+=np.array(x['cball'])/len(rows)
    return np.cumsum(h)
def climb(c):return {r:round(float(np.log2(c[2*r]/c[r])),2) for r in(4,6,8,10,12,14,16)}# exponent between r and 2r. 3 for ordinary three-dimensional space
def spread(rows):# upper quarter less lower quarter of the distances, record by record. A fixed offset cancels
    v=[]
    for x in rows:h=np.array(x['cball']);c=np.concatenate([[0],np.cumsum(h)/h.sum()]);v.append(np.interp(.75,c,np.arange(len(c))-.5)-np.interp(.25,c,np.arange(len(c))-.5))
    return round(float(np.mean(v)),2)
def profile(runs):# sizes of the moments, centred and averaged, against the cos^2 shape of a round universe
    A=[];d=np.arange(-19,20)
    for x in runs:w=np.array(x['walls'],float);z=np.angle((w**2*np.exp(2j*np.pi*np.arange(40)/40)).sum())/(2*np.pi)*40;A.append(np.interp((z+d)%40,np.arange(41),np.append(w,w[0])))
    A=np.mean(A,0);low=A.min();best=min((float(np.abs(np.where(abs(d)<np.pi*W/2,H*np.cos(d/W)**2,0)+low-A).sum()/A.sum()),float(W)) for W in np.arange(4,14,.25) for H in np.linspace(.8,1.2,21)*(A.max()-low))
    return dict(misfit=round(best[0],3),half_width=round(best[1]*np.pi/2,1),sizes=[round(float(x)) for x in A])
def inside(rows):# single moments: mean distance and walk within them, against their size
    P=np.array([m for x in rows for m in x['moments']]);e=np.exp(np.arange(np.log(100),np.log(P[:,0].max()),.35));c=np.array([P[(P[:,0]>=a)&(P[:,0]<b)].mean(0) for a,b in zip(e,e[1:]) if ((P[:,0]>=a)&(P[:,0]<b)).sum()>20])
    return dict(sizes=[round(float(x)) for x in c[:,0]],distance=[round(float(x),2) for x in c[:,1]],by_distance=[round(float(x),2) for x in np.diff(np.log(c[:,0]))/np.diff(np.log(c[:,1]))],by_walk=[round(float(x),2) for x in -2*np.log2(c[:,4]/c[:,3])])
if __name__=='__main__':
    if MODE=='run':
        with Pool(4) as p:print(list(p.map(go,J)))
    else:
        R={};S={8000:('narrow','wide'),16000:('narrow','wide'),32000:('narrow','wide'),64000:[j[0].split('_')[-1] for j in J]}
        for n,s in S.items():
            runs=[space.load(f'one3_1_{n}_{x}') for x in s];q=[r for x in runs for r in x];b=[space.bodies(x) for x in runs]
            R[f'one-way, 3, {n}']=dict(middle=[round(space.median(x),2) for x in runs],middle_by_half=[round(float(np.mean([space.median(x[:len(x)//2]) for x in runs])),2),round(float(np.mean([space.median(x[len(x)//2:]) for x in runs])),2)],spread=spread(q),thickness=[round(float(x['thickness']),1) for x in b],moment=[round(float(x['moment'])) for x in b],content=round(float(np.mean([x['content'] for x in b]))),walks=[round(space.walk(q,*w),2) for w in((10,30),(30,100),(100,300))],profile=profile(q),climb=climb(count(q)))
        R['inside a moment, 3']=inside([r for n,s in S.items() for x in s for r in space.load(f'one3_1_{n}_{x}')]);R['inside a moment, 4']=inside([r for n in(16000,64000) for s in('narrow','wide') for r in space.load(f'one4_5.8_{n}_{s}')])
        for n in(16000,64000):q=[r for s in('narrow','wide') for r in space.load(f'one4_5.8_{n}_{s}')];R[f'one-way, 4, {n}']=dict(spread=spread(q),climb=climb(count(q)))
        for k in('none3_0','none3_5','birth3_0','birth3_5'):R[k]={n:dict(spread=spread(space.load(f'{k}_{n}')),climb=climb(count(space.load(f'{k}_{n}')))) for n in(4000,16000)}
        ns=[8000,16000,32000,64000];x=[R[f'one-way, 3, {n}'] for n in ns];f=lambda k:[float(np.mean(y[k])) for y in x]
        R['reading of each doubling']={k:[round(float(np.log(2)/np.log(b/a)),2) for a,b in zip(f(k),f(k)[1:])] for k in('middle','spread')}
        R['from 8,000 to 64,000']=dict(middle=round(space.growth(ns,f('middle')),2),spread=round(space.growth(ns,f('spread')),2),thickness=round(space.growth(f('content'),f('thickness')),2),moment=round(1/(1-1/space.growth(f('content'),f('moment'))),2))
        json.dump(R,open(f'{space.HERE}/larger.json','w'),indent=1)
        for k,v in R.items():print(k,json.dumps(v))
