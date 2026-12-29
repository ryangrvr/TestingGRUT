"""Two cells share a piece. Its four walls have the same sizes for both. The other six sizes of each cell are by chance, and so the bodies want different shapes for the shared piece. Do the cells hear of it? For NO_BODY_GIVEN.md.
python neighbours.py run     the frozen test; writes neighbours_runs.json
python neighbours.py score   once; writes neighbours.json"""
import sys,os,json,math,time,itertools as it
argv4=list(sys.argv);HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['x','n']
import numpy as np
from valleys import *
from soft import spread,flat3
def cell(seed,base,k):g=np.random.default_rng(seed);return {p:(base if 0 in p else int(base+2*g.integers(-k,k+1))) for p in P10}
def shared(j,d=6):# the state of piece 0 when the rest of the cell is not asked: by the whole rule, and by the gluing rule alone
    s=Ten(j);e,v,F=settle(s,np.random.default_rng(1));B=valley(s,F,d);w,u=Small(s,B).lowest(1);y=u[:,0].reshape(B[0].shape[1],-1);r=B[0]@(y@y.conj().T)@B[0].conj().T;xs,T=rings(s);W=[i+1. for i in s.I];R=0
    for a,x in enumerate(xs):
        for b,z in enumerate(xs):M=(T[1][a]*T[1][b]*W[3][:,None])@(T[2][a]*T[2][b]*W[1][:,None])@(T[3][a]*T[3][b]*W[4][:,None]);R=R+(x+1.)*(z+1.)*np.einsum('id,jd,dc,ci,cj->ij',T[0][a],T[0][b],M,T[4][a]*W[2][:,None],T[4][b],optimize=True)
    h=np.sqrt(W[0]);R=R*h[:,None]*h;return dict(rule=r,glued=R/np.trace(R),edges=s.edges2,sizes=[j[p] for p in P10])
def alike(a,b):return float(np.trace(a@b).real/math.sqrt(np.trace(a@a).real*np.trace(b@b).real))
def apart(p,q):# how far two shapes of the shared piece are apart, in the spread of a sharp shape
    f=lambda e:np.array([e[P10.index((a,b))] for a,b in it.combinations((1,2,3,4),2)])
    def corners3(x):M=np.zeros((4,4));[(M.__setitem__((a,b),y),M.__setitem__((b,a),y)) for (a,b),y in zip(it.combinations(range(4),2),x)];G=(M[0,1:,None]+M[0,None,1:]-M[1:,1:])/2;return np.vstack([np.zeros(3),np.linalg.cholesky(G)])
    x,y=f(p),f(q);d=x-y;return float(d@spread(corners3((x+y)/2))@d)
if __name__=='__main__' and argv4[1:]==['pilot']:
    from multiprocessing import Pool
    J=[j for j in (cell(s,24,2) for s in range(1,60)) if (body_of(j) or 0)>.5][:8]
    with Pool(4) as p:C=p.map(shared,J)
    L=[(apart(a['edges'],b['edges']),alike(a['rule'],b['rule']),alike(a['glued'],b['glued'])) for a,b in it.combinations(C,2)];L.sort();[print('apart^2 %.2f'%x,'alike by the rule %.3f'%y,'-log/apart^2 %.2f'%(-math.log(y)/x if y>0 else 0),'by gluing alone %.3f'%z) for x,y,z in L]
if __name__=='__main__' and argv4[1:]==['run']:
    from multiprocessing import Pool
    J=[j for j in (cell(s,26,2) for s in range(401,480)) if (body_of(j) or 0)>.5][:10]
    with Pool(4) as p:C=p.map(shared,J,chunksize=1)
    json.dump([dict(one=a['sizes'],two=b['sizes'],apart=apart(a['edges'],b['edges']),rule=alike(a['rule'],b['rule']),glued=alike(a['glued'],b['glued'])) for a,b in it.combinations(C,2)],open(f'{HERE}/neighbours_runs.json','w'),indent=1);print('done')
if __name__=='__main__' and argv4[1:]==['score']:
    R=json.load(open(f'{HERE}/neighbours_runs.json'));x=np.array([r['apart'] for r in R]);y=np.array([r['rule'] for r in R]);z=np.array([r['glued'] for r in R]);far=x>=2;near=x<=.3;c=float(np.corrcoef(x,-np.log(y))[0,1]);V='nothing is said' if far.sum()<8 else 'yes' if y[far].max()<=.3 and c>=.8 else 'no' if np.median(y[far])>=.7 else 'not decided';D='nothing is said' if far.sum()<8 else 'yes' if z[far].min()>=.85 else 'no' if np.median(z[far])<=.5 else 'not decided'
    json.dump(dict(neighbours_hear_the_shape=V,gluing_alone_is_deaf=D,pairs=len(x),far_pairs=int(far.sum()),rule_far=[float(y[far].min()),float(np.median(y[far])),float(y[far].max())],glued_far=[float(z[far].min()),float(np.median(z[far])),float(z[far].max())],rule_near=[float(y[near].min()),float(y[near].max())] if near.any() else None,goes_together=c),open(f'{HERE}/neighbours.json','w'),indent=1);print(open(f'{HERE}/neighbours.json').read())
