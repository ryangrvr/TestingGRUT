"""Is gravity heard in the number of tones? Spaces glued from equal cells. For WORLD_FROM_TONES.md.
python hear_gravity.py run      a few minutes; writes hear_gravity_runs.json
python hear_gravity.py score    once; writes hear_gravity.json"""
import sys,os,json,itertools,time
import numpy as np
from collections import Counter
from scipy import sparse as sp
from scipy.linalg import eigh
HERE=os.path.dirname(os.path.abspath(__file__));ARG=sys.argv
def fine(C,m):# every cell cut into m^3 small ones. Points are named by which corners they lie between, so that glued walls agree
    id={};E=[]
    pts=[p for p in itertools.product(range(m+1),repeat=4) if sum(p)==m];cube=[]
    # a cell as the ordered region 0<=x<=y<=z<=m, cut by its unit cubes along the diagonals
    for x,y,z in itertools.product(range(m),repeat=3):
        for pm in itertools.permutations(range(3)):
            q=[np.array([x,y,z])]
            for a in pm:v=q[-1].copy();v[a]+=1;q.append(v)
            if all(0<=v[0]<=v[1]<=v[2]<=m for v in q):cube.append([tuple(map(int,(v[0],v[1]-v[0],v[2]-v[1],m-v[2]))) for v in q])
    assert len(cube)==m**3
    for c in C:
        c=sorted(c);nm={p:id.setdefault(tuple((c[i],p[i]) for i in range(4) if p[i]),len(id)) for p in pts};E+=[[nm[p] for p in t] for t in cube]
    R=np.array([[0,0,0],[1,0,0],[.5,3**.5/2,0],[.5,3**.5/6,(2/3)**.5]]);X=np.array([[sum(p[i]*R[i,k] for i in range(4))/m for k in range(3)] for t in cube for p in t]).reshape(-1,4,3);X=np.tile(X,(len(C),1,1));return np.array(E),X,len(id)
def tones(C,m,upto):
    E,X,n=fine(C,m);M=X[:,1:]-X[:,:1];vol=np.abs(np.linalg.det(M))/6;g=np.linalg.inv(M).transpose(0,2,1);g=np.concatenate([-g.sum(1,keepdims=True),g],1);K=np.einsum('cia,cja->cij',g,g)*vol[:,None,None];B=vol[:,None,None]/20*(np.ones((4,4))+np.eye(4));r=np.repeat(E,4,1).ravel();c=np.tile(E,(1,4)).ravel();K=sp.csr_matrix((K.ravel(),(r,c)),shape=(n,n));B=sp.csr_matrix((B.ravel(),(r,c)),shape=(n,n))
    return eigh(K.toarray(),B.toarray(),eigvals_only=True,subset_by_index=[0,min(n,upto)-1]),n
f=lambda b:(2*np.pi/b-b/2/np.pi)/12;A0=np.arccos(1/3)
def glued(seed,moves):# begin with five cells. Cut one cell into four, or turn two into three, at random
    rng=np.random.default_rng(seed);C=[c for c in itertools.combinations(range(5),4)];n=5
    while moves:
        links={e for c in C for e in itertools.combinations(c,2)}
        if rng.random()<.45:c=C.pop(int(rng.integers(len(C))));C+=[tuple(sorted([v for v in c if v!=u]+[n])) for u in c];n+=1;moves-=1;continue
        w=Counter(t for c in C for t in itertools.combinations(c,3));t=list(w)[int(rng.integers(len(w)))];a,b=[c for c in C if set(t)<=set(c)];x,y=[next(v for v in c if v not in t) for c in(a,b)]
        if x==y or tuple(sorted((x,y))) in links:continue
        C=[c for c in C if c not in(a,b)]+[tuple(sorted((x,y,*e))) for e in itertools.combinations(t,2)];moves-=1
    return C
def predicted(C):# size times turn at every joint, as it is heard; the same with the turn taken as small; and only the number of joints that are bent
    d=Counter(e for c in C for e in itertools.combinations(sorted(c),2));return float(sum(f(k*A0) for k in d.values())),float(sum(2*np.pi-k*A0 for k in d.values())/(12*np.pi)),dict(sorted(Counter(d.values()).items()))
def heard(C,ms=(7,10,13),ts=np.array([.03,.035,.04,.045,.05,.06])):# count the tones, each fading with its pitch. Take away the volume. What is left grows with t at the joints and with t^1.5 at the corners
    V=len(C)/6/2**.5;Y=[];need=int(V*(18/ts[0])**1.5/(6*np.pi**2)*1.2)+40
    for m in ms:w,n=tones(C,m,need);Y.append([(4*np.pi*t)**1.5*np.exp(-t*w).sum() for t in ts])
    h=1/np.array(ms,float)**2;y=np.linalg.solve(np.column_stack([np.ones(3),h,h*h]),np.array(Y))[0];D=np.column_stack([4*np.pi*ts,ts**1.5]);return float(np.linalg.lstsq(D/y[:,None],(y-V)/y,rcond=None)[0][0]),float(V)
def one(j):t=time.time();C=glued(*j);a,b,d=predicted(C);x,V=heard(C);r=dict(seed=j[0],cells=len(C),joints=d,heard=x,size_times_turn=a,if_turns_were_small=b,volume=V,seconds=time.time()-t);print({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()},flush=True);return r
JOBS=[(9300+i,3+i%4) for i in range(10)]
def score():
    A=json.load(open(f'{HERE}/hear_gravity_runs.json'));h,p=np.array([r['heard'] for r in A]),np.array([r['size_times_turn'] for r in A]);v=np.array([r['volume'] for r in A]);off=abs(h/p-1);c=float(np.corrcoef(h,p)[0,1]);s,i=np.polyfit(p,h,1);V='gravity is heard' if off.max()<.08 and c>.97 and p.max()/p.min()>1.3 else 'it is not' if off.mean()>.25 or c<.7 else 'not decided';json.dump(dict(verdict=V,off_worst=float(off.max()),off_mean=float(off.mean()),correlation=c,slope=float(s),range=[float(p.min()),float(p.max())],correlation_with_volume=float(np.corrcoef(h,v)[0,1])),open(f'{HERE}/hear_gravity.json','w'),indent=1);print(open(f'{HERE}/hear_gravity.json').read())
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(int(ARG[2]) if len(ARG)>2 else 4) as p:A=p.map(one,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/hear_gravity_runs.json','w'),indent=1);print('done')
if __name__=='__main__' and ARG[1]=='try':one((int(ARG[2]),int(ARG[3])))
if __name__=='__main__' and ARG[1]=='show':print([(j,len(glued(*j)),[round(x,3) for x in predicted(glued(*j))[:2]]) for j in JOBS])
if __name__=='__main__' and ARG[1]=='score':score()
