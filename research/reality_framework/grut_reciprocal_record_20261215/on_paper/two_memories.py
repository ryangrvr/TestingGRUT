"""Can one world hold two different memories, and does that shape it? For TWO_MEMORIES.md. The world is that of one_film.py. Now the links feel what the places hold: a link between two that differ costs just what it costs the places themselves.
python two_memories.py run      the frozen test; writes two_memories_runs.json
python two_memories.py score    once; writes two_memories.json"""
import sys,os,json,time
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x','n'];import one_film as o;np=o.np
from scipy.sparse.csgraph import connected_components
REST=1.2# restlessness of the places, and of the links towards what the places hold
class World(o.World):
    feel=False;s=None
    def move(w,T,rng):
        i=rng.integers(len(w.L));a,b=w.L[i];A=w.A
        if rng.random()<.8:v=np.nonzero(A[b])[0];v=v[rng.integers(len(v))];q=[j for j,(c,d) in enumerate(w.L) if (c==v or d==v) and j!=i];j=q[rng.integers(len(q))]
        else:j=rng.integers(len(w.L))
        c,d=w.L[j]
        if len({a,b,c,d})<4 or A[a,d] or A[c,b]:return
        s=w.s;g=(s[a]-s[c])*(s[d]-s[b])/REST if w.feel else 0.# what is gained by joining like with like
        if g<0 and rng.random()>=np.exp(g):return
        for x,y,v in((a,b,0),(c,d,0),(a,d,1),(c,b,1)):A[x,y]=A[y,x]=v
        E=w.cost()
        if E<=w.E or rng.random()<np.exp((w.E-E)/T+(g if g>0 else 0.)):w.E=E;w.L[i],w.L[j]=(a,d),(c,b)
        else:
            for x,y,v in((a,d,0),(c,b,0),(a,b,1),(c,d,1)):A[x,y]=A[y,x]=v
def follow(w,rng):# one round: every place says yes or no as its neighbours do, but not strictly
    for x in rng.permutation(w.n):w.s[x]=1. if rng.random()<1/(1+np.exp(-2*(w.A[x]@w.s)/REST)) else -1.
def look(w,kind):
    A,s,n=w.A,w.s,w.n;parts=connected_components(A)[0];r,q=w.M(n,slice(7,9));l,U=np.linalg.eigh(np.diag(A.sum(1))-A);d=s-s.mean();f=U[:,1];few=min((s>0).mean(),(s<0).mean())
    return dict(places=n,parts=int(parts),hops=o.hops(A) if parts==1 else None,real=float(r),network=float(q),cost=w.E/n,fewer=float(few),unlike_links=float(sum(s[a]!=s[b] for a,b in w.L))/len(w.L),lowest_pitch=float(l[1]),lowest_tone_is_the_memory=float(abs(f@d)/max(np.linalg.norm(d),1e-9)) if few>.05 else None)
SIZES=(40,80,160);PER=250
def film(j):
    law,kind,feel,start,seed,top=j;t=time.time();rng=np.random.default_rng(seed);w=World(o.begin(rng),law,kind);w.feel=feel;w.s=np.ones(10)
    if start=='two':# five of the first ten say no: those that hear the lowest tone on one side
        f=np.linalg.eigh(np.diag(w.A.sum(1))-w.A)[1][:,1];w.s[np.argsort(f)[:5]]=-1.
    out=[];due=1.
    while w.n<top:
        s0=w.s;w.s=np.append(s0,rng.choice([-1.,1.]));w.grow(rng);due-=1
        for k in range(PER):w.move(.1*(1-.8*k/PER) if law!='none' else 1.,rng)
        while due<1:follow(w,rng);due+=o.BUD*w.n
        if w.n in SIZES:out.append(look(w,kind))
    return dict(law=law,kind=kind,feel=feel,start=start,seed=seed,sizes=out,seconds=time.time()-t)
JOBS=[('music',k,f,'two',s,160) for s in range(9841,9847) for k in('solid','sheet') for f in(True,False)]
if __name__=='__main__' and ARG[1]=='run':
    with o.Pool(4) as p:A=p.map(film,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/two_memories_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/two_memories_runs.json'));m=lambda x:float(np.mean(x));T={};R={}
    for k in('solid','sheet'):
        for f in(True,False):g=[a['sizes'][-1] for a in A if a['kind']==k and a['feel']==f];T[f"{k}, links {'feel' if f else 'do not feel'}"]={q:m([x[q] for x in g]) for q in('hops','lowest_pitch','fewer','unlike_links')}
        a,b=T[f'{k}, links feel'],T[f'{k}, links do not feel'];R[k]=dict(steps=a['hops']/b['hops'],lowest_pitch=a['lowest_pitch']/b['lowest_pitch'])
    off=[(abs(r['steps']-1),abs(r['lowest_pitch']-1)) for r in R.values()];V='it does not shape the space' if all(a<=.02 and b<=.12 for a,b in off) else 'it shapes the space' if any(a>=.05 or b>=.25 for a,b in off) else 'not decided'
    json.dump(dict(verdict=V,feel_over_not=R,table=T),open(f'{HERE}/two_memories.json','w'),indent=1);print(V,R);[print(k,{a:round(b,3) for a,b in v.items()}) for k,v in T.items()]
