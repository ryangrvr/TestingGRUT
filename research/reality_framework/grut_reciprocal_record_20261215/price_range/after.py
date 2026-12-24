"""Written after the scored run. It changes no gate and gives no verdict.
python after.py scored_scratch      what the unsettled price was doing, and whether the distance reading knows ordinary space when it meets it"""
import sys,json,itertools
from math import erfc
import numpy as np
from scipy.spatial import ConvexHull
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
D=sys.argv[1];sys.argv=['x',D,'none']
import prices as f
load=lambda n:list(map(json.loads,open(f'{f.OUT}/{n}.jsonl')))
rounds=lambda x,n:x['time'][1]*(n/x['N'])**.25
J=json.load(open(f'{f.HERE}/prices.json'))['readings'];R={}
# ---- 1. the unsettled price
R['8,000 cells, rounds in twelfths of the whole run; the first four are settling']={str(a):{t:[round(float(np.mean([rounds(x,8000) for x in q])),1) for q in np.array_split(load(f'{a}_8000_{t}'),12)] for t in('short','long')} for a in f.PRICES}
def slow(a,n):# spread of duration between fifths of a scored run, in percent of its mean, both starts together
    b=[np.mean([rounds(x,n) for x in q]) for t in('short','long') for q in np.array_split([x for x in load(f'{a}_{n}_{t}') if not x['warm']],5)];return round(100*float(np.std(b,ddof=1)/np.mean(b)),1)
R['slow swings: spread between fifths of a scored run, percent of duration']={str(a):{n:slow(a,n) for n in f.SIZES} for a in f.PRICES}|{'planned for':{n:round(5.5*(t/(f.SWEEPS[n][1]/5))**.5,1) for n,t in zip(f.SIZES,(4000,7500,15000,35000))}}
miss=lambda s:round(100*erfc(10/(s*(2/5)**.5)/2**.5),1)# chance that two settled runs end more than 10% apart, if fifths of a run are independent. If they are not, it is larger
R['chance that a settled price misses the settling gate, percent, with those swings']={k:{n:miss(s) for n,s in v.items()} for k,v in R['slow swings: spread between fifths of a scored run, percent of duration'].items()}
# ---- 2. the same distance reading on spaces known to be ordinary
rng=np.random.default_rng(5)
def far(nb,k=60):# mean number of walls between two cells, as in the engine
    n=len(nb);A=csr_matrix((np.ones(nb.size),(np.repeat(np.arange(n),nb.shape[1]),nb.ravel())),(n,n));assert abs(A-A.T).sum()==0
    return float(shortest_path(A,unweighted=True,indices=rng.choice(n,min(k,n),replace=False)).mean())
def ball(d,p):# random points on a round d-sphere, joined as their hull
    x=rng.normal(size=(p,d+1));return ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).neighbors
def flat(d,L):# a flat space closed on itself: L^d cubes, each cut into d! cells
    P=list(itertools.permutations(range(d)));I={p:i for i,p in enumerate(P)};m=len(P);pos=np.array(list(itertools.product(range(L),repeat=d)));w=L**np.arange(d)[::-1];b=pos@w;nb=np.empty((len(pos)*m,d+1),int)
    for i,p in enumerate(P):
        for j in range(1,d):q=list(p);q[j-1],q[j]=q[j],q[j-1];nb[b*m+i,j-1]=b*m+I[tuple(q)]
        u=pos.copy();u[:,p[0]]=(u[:,p[0]]+1)%L;nb[b*m+i,d-1]=(u@w)*m+I[p[1:]+p[:1]];u=pos.copy();u[:,p[-1]]=(u[:,p[-1]]-1)%L;nb[b*m+i,d]=(u@w)*m+I[p[-1:]+p[:-1]]
    return nb
def steps(n,v):n,v=np.array(n,float),np.array(v,float);return dict(cells=[int(round(x)) for x in n],distance=[round(float(x),2) for x in v],power_between=[round(float(x),3) for x in np.diff(np.log(v))/np.diff(np.log(n))],added_per_doubling=[round(float(x),2) for x in np.diff(v)/np.diff(np.log2(n))])
def balls(d,ps,k):
    q=[[(len(b),far(b)) for b in(ball(d,p) for _ in range(k))] for p in ps];return steps([np.mean([a for a,_ in t]) for t in q],[np.mean([b for _,b in t]) for t in q])
R['middle distance in four dimensions']={'ordinary: round sphere, random points':balls(4,(104,190,350,660),4),'ordinary: flat, regular':steps([L**4*24 for L in(3,4,5)],[far(flat(4,L)) for L in(3,4,5)])}|{f'ours, a = {a}':steps(f.SIZES,J[str(a)]['distance']['values']) for a in f.PRICES}
R['middle distance inside space at one instant, three dimensions']={'ordinary: round sphere, random points':balls(3,(20,34,60,110,180),40),'ordinary: flat, regular':steps([L**3*6 for L in(3,4,5,6)],[far(flat(3,L)) for L in(3,4,5,6)])}|{f'ours, a = {a}':steps(J[str(a)]['instant']['sizes'],J[str(a)]['instant']['distance']) for a in f.PRICES}
json.dump(R,open(f'{f.HERE}/after.json','w'),indent=1)
for k,v in R.items():
    print(k)
    for a,b in v.items():print('  ',a,json.dumps(b))
