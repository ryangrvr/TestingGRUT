"""A line that has to remember one yes, and who helps it. A toy, for NOTHING.md, section 7. Every part, helpers too, slips with a chance of 5 in 100 at every step.    python toybox.py     under a minute; writes toybox.json"""
import os,json
import numpy as np
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));P=.05;RUNS=400;LONG=20000
def life(j):# steps until one run in four has it wrong (half of the worlds no longer know)
    kind,n=j;rng=np.random.default_rng(n+len(kind));L=int(round(n**.5));x=np.ones((RUNS,n),bool);slip=lambda y:y^(rng.random(y.shape)<P);t=0;recent=[]
    while t<LONG:
        t+=1
        if kind=='alone in a row: each asks its two neighbours':x=slip((x.astype(int)+np.roll(x,1,1)+np.roll(x,-1,1))>1)
        elif kind=='one viewer who sees the whole row and never slips':x=slip(np.repeat((x.mean(1)>.5)[:,None],n,1))
        elif kind=='one viewer who sees the whole row and can slip':o=slip((x.mean(1)>.5)[:,None]);x=slip(np.repeat(o,n,1))
        elif kind=='as many viewers as places, each sees the whole row, all can slip':o=slip(np.repeat((x.mean(1)>.5)[:,None],n,1));x=slip(np.repeat((o.mean(1)>.5)[:,None],n,1))
        else:s=x.reshape(RUNS,L,L).astype(int);x=slip((s+np.roll(s,1,1)+np.roll(s,1,2)>1).reshape(RUNS,n))
        recent.append((x.mean(1)>.5).mean())
        if len(recent)>20:recent.pop(0)
        if t>=20 and np.mean(recent)<.75:return kind,n,t
    return kind,n,LONG
KINDS=['alone in a row: each asks its two neighbours','one viewer who sees the whole row and can slip','one viewer who sees the whole row and never slips','as many viewers as places, each sees the whole row, all can slip','in a sheet: each asks two neighbours, one in each direction']
if __name__=='__main__':
    with Pool(4) as p:R=p.map(life,[(k,n) for n in(81,25,9) for k in KINDS],chunksize=1)
    O={k:{str(n):next(t for a,b,t in R if a==k and b==n) for n in(9,25,81)} for k in KINDS};json.dump(O,open(f'{HERE}/toybox.json','w'),indent=1)
    for k,v in O.items():print(v,k)
