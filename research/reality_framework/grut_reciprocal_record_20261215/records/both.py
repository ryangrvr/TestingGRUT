"""The frozen test of BOTH_HOLD.md.
python both.py scratch check          the sampler against exact counts, about two minutes
python both.py scratch run            about 40 minutes on four cores
python both.py scratch score          once; writes both.json"""
import sys,os,json,subprocess,time
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations as C
from multiprocessing import Pool
import numpy as np
from scipy.spatial import ConvexHull
HERE=os.path.dirname(os.path.abspath(__file__));OUT,MODE=os.path.abspath(sys.argv[1]),sys.argv[2];V={2010:320,4144:640,8300:1280};N=list(V);KINDS=(24,32);BEGIN=('crumpled','stretched')
PLAN={2010:(15000,40,200),4144:(18000,30,200),8300:(22000,24,200)}# sweeps to settle, readings, sweeps between them
def sphere(m,seed):x=np.random.default_rng(seed).normal(size=(m,4));c=ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices;return f'{len(c)} '+' '.join(map(str,c.ravel()))+'\n'
def cells(text,**a):return subprocess.run([f'{OUT}/cells',*(f'{k}={v}' for k,v in a.items())],input=text,capture_output=True,text=True)
def begin(kind,n,seed):# crumpled: nothing held. stretched: 16 kinds at places only
    Q=16 if kind=='stretched' else 0;q=cells(sphere(V[n],seed),cells=n,sites=V[n],places=Q,fixed=1,warm=6000 if Q else 1500,every=1,readings=1,seed=seed,mu=2+.13*Q,near=.01,wait=2e8);assert not q.returncode,q.stderr;return q.stdout
def go(j):
    K,n,kind=j;seed=26200000+100*K+n+len(kind);warm,k,every=PLAN[n];t=time.time();first=begin(kind,n,seed);q=cells(first,cells=n,sites=V[n],things=K,places=K,fixed=1,warm=warm,every=every,readings=k,seed=seed,mu=2+1.47*K,near=.01,wait=4e8)
    if q.returncode:return (*j,q.stderr[-200:])
    open(f'{OUT}/both_{K}_{n}_{kind}.txt','w').write(q.stdout);open(f'{OUT}/first_{K}_{n}_{kind}.txt','w').write(first);print(j,round(time.time()-t),'s',flush=True);return (*j,'')
def control(n):# nothing held
    q=cells(sphere(V[n],n+77),cells=n,sites=V[n],fixed=1,warm=2500,every=60,readings=16,seed=n,mu=2,near=.01,wait=4e8);assert not q.returncode;open(f'{OUT}/none_{n}.txt','w').write(q.stdout)
def read(t):return np.array([list(map(float,l.split())) for l in subprocess.run([f'{OUT}/reach'],input=t,capture_output=True,text=True,check=True).stdout.splitlines()])
def facts(z,n):
    d=np.exp(z[:,2]/100)*(n/z[:,0])**(1/3);b=np.cumsum(np.concatenate([np.ones((len(z),1)),z[:,6:]],1),1).mean(0);return dict(distance=float(d.mean()),points=float(100*np.log(d.mean())),later_less_earlier=float(100*np.log(d[len(d)//2:].mean()/d[:len(d)//2].mean())),crowd=float(z[:,3].mean()),busiest=float(z[:,5].mean()),within={r:float(b[r]) for r in(2,4,6,8,10,12,16)})
def score():
    F={'ordinary space':{n:facts(read(''.join(sphere(V[n],9000+i) for i in range(16))),n) for n in N},'nothing held':{n:facts(read(open(f'{OUT}/none_{n}.txt').read()),n) for n in N}};S={}
    for K in KINDS:
        F[f'{K} of each']={}
        for n in N:
            p=[facts(read(open(f'{OUT}/both_{K}_{n}_{b}.txt').read()),n) for b in BEGIN];q=[facts(read(open(f'{OUT}/first_{K}_{n}_{b}.txt').read()),n)['points'] for b in BEGIN];S[f'{K} of each, {n} cells']=dict(began_at=q,ended_at=[x['points'] for x in p],crowd=[x['crowd'] for x in p],later_less_earlier=[x['later_less_earlier'] for x in p]);F[f'{K} of each'][n]={k:({r:(p[0][k][r]+p[1][k][r])/2 for r in p[0][k]} if k=='within' else (p[0][k]+p[1][k])/2) for k in p[0]}
    G={}
    for k,f in F.items():
        g=[(f[b]['distance']-f[a]['distance'])/(b**(1/3)-a**(1/3)) for a,b in zip(N,N[1:])];G[k]=dict(gain_per_step=g,ratio=g[1]/g[0],power=[(f[b]['points']-f[a]['points'])/(100*np.log(b/a)) for a,b in zip(N,N[1:])],growth_within_8_steps=[f[b]['within'][8]/f[a]['within'][8]-1 for a,b in zip(N,N[1:])],busiest_falls_to=[f[b]['busiest']/f[a]['busiest'] for a,b in zip(N,N[1:])],from_6_to_12_steps=[f[n]['within'][12]/f[n]['within'][6] for n in N])
    o=G['ordinary space'];ordinary=lambda k:{'distance gains as in three dimensions':.85<=G[k]['ratio']<=1.15,'no crowding within 8 steps':G[k]['growth_within_8_steps'][1]<=1.5*o['growth_within_8_steps'][1],'no crowded place':all(x<=.6 for x in G[k]['busiest_falls_to']) and all(F[k][n]['crowd']<=30 for n in N)}
    met={K:all(abs(np.subtract(*S[f'{K} of each, {n} cells']['ended_at']))<=4 and abs(np.subtract(*S[f'{K} of each, {n} cells']['crowd']))<=1 for n in N) for K in KINDS};A={f'{K} of each':{'the two beginnings meet':bool(met[K]),**ordinary(f'{K} of each')} for K in KINDS};c=ordinary('nothing held')
    answer={k:'not decided: the beginnings differ' if not v['the two beginnings meet'] else 'ordinary distances' if all(v.values()) else 'not ordinary' for k,v in A.items()};return dict(verdict='the control does not fail' if all(c.values()) else 'works' if all(x=='ordinary distances' for x in answer.values()) else 'does not pass',answers=answer,checks=A,control_nothing_held=c,beginnings=S,comparison=G,readings=F)
def forests(E):
    @lru_cache(None)
    def f(e):
        if not e:return 1
        (a,b),k=e[0];m=Counter()
        for (x,y),c in e[1:]:
            x,y=(a if x==b else x),(a if y==b else y)
            if x!=y:m[min(x,y),max(x,y)]+=c
        return f(e[1:])+k*f(tuple(sorted(m.items())))
    return f(tuple(sorted(((min(a,b),max(a,b)),1) for a,b in E)))
def symmetries(s):
    Z=set(map(frozenset,s));W=sorted(set().union(*Z));deg=Counter(v for x in Z for v in x);nb={v:[c for c in Z if v in c] for v in W}
    def go(i,m,used):
        if i==len(W):return 1
        n=0
        for w in W:
            if w in used or deg[w]!=deg[W[i]]:continue
            m[W[i]]=w
            if all(frozenset(m[u] for u in c) in Z for c in nb[W[i]] if all(u in m for u in c)):n+=go(i+1,m,used|{w})
            del m[W[i]]
        return n
    return go(0,{},frozenset())
TABLE=[]
def exact(j):# time spent in every space of at most 7 sites, told apart by how many cells touch each site
    K,Q,fixed=j;mu,nu=.5+1.3*K+.35*Q,.4-.2*K+1.0*Q;w=defaultdict(float)
    for k,n,s,a,f,p in TABLE:
        if n==7 or not fixed:w[k]+=f**K*p**Q/a*np.exp(-mu*s-nu*n)
    z=sum(w.values());q=cells('',exact=40000000,shapes=1,most=7,things=K,places=Q,fixed=fixed,mu=mu,nu=nu,seed=4);h={l.split(':')[0]:int(l.split(':')[1]) for l in q.stdout.splitlines()};n=sum(h.values());return f'{K} at cells, {Q} at places'+(', places fixed' if fixed else ''),max(abs(h.get(k,0)/n-w[k]/z) for k in w)
def check():
    sys.path.insert(0,f'{HERE}/../shortcuts');import count
    for s in count.shapes(7):
        c=[tuple(sorted(x)) for x in s];t=defaultdict(list)
        for i,x in enumerate(c):
            for y in C(x,3):t[y].append(i)
        d=Counter(v for x in c for v in x);TABLE.append((' '.join(map(str,sorted(d.values())))+' ',len(d),len(c),symmetries(c),forests([tuple(v) for v in t.values()]),forests(list({q for x in c for q in C(x,2)}))))
    with Pool(4) as p:R=dict(p.map(exact,[(0,0,0),(1,1,0),(0,3,0),(3,0,0),(4,4,0),(1,1,1),(4,4,1),(2,2,1)],chunksize=1))
    print('largest difference from the exact share of time:',{k:round(float(v),4) for k,v in R.items()});assert max(R.values())<.003
if __name__=='__main__':
    for o,d in(('cells','.'),('reach','../on_paper')):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{d}/{o}.cpp'],check=True)
    if MODE=='check':check()
    if MODE=='run':
        with Pool(4) as p:c=p.map_async(control,N,chunksize=1);print('failed:',[x for x in p.imap(go,[(K,n,b) for n in reversed(N) for K in reversed(KINDS) for b in BEGIN]) if x[3]]);c.get()
    if MODE=='score':R=score();json.dump(R,open(f'{HERE}/both.json','w'),indent=1);print(json.dumps({k:R[k] for k in('verdict','answers','checks','control_nothing_held','beginnings','comparison')},indent=1))
