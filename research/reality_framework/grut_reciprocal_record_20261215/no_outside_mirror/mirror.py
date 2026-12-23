"""python mirror.py scratch run|score   About 6 minutes on four cores. Cases, seeds and gates are fixed in TEST.md.
A network is three permutations of the sites: P[a][v] is the site that the link leaving v along direction a arrives at.
Shear t weights the links of direction x, y, z by exp(-t/r2), exp(t/r2), 1. The two tensor waves then cost
f = mean sqrt(eigenvalue) per site of the weighted graph Laplacian. The shear cost is (f(t)+f(-t))/2 - f(0)."""
import json,subprocess,sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
here=Path(__file__).resolve().parent;I=1.7;SEED=27122600;QUICK=False
def crystal(L):
    v=np.arange(L**3).reshape(L,L,L);return [np.roll(v,-1,a).ravel() for a in range(3)]
def lap(p):
    N=len(p);M=np.zeros((N,N));i=np.arange(N);np.add.at(M,(i,i),2);np.add.at(M,(i,p),-1);np.add.at(M,(p,i),-1);return M
def f(P,s):return np.sqrt(np.maximum(np.linalg.eigvalsh(sum(np.exp(a)*lap(p) for a,p in zip(s,P))),0)).mean()
sh=lambda t:np.array([-t,t,0])/2**.5
def cost(P,t):return (f(P,sh(t))+f(P,sh(-t)))/2-f(P,sh(0))
class Net:# links with their neighbor counts, so that a swap that doubles a link or closes a loop on one site is refused
    def __init__(s,P):
        s.P=[p.copy() for p in P];s.N=len(P[0]);s.A=np.zeros((s.N,s.N),int)
        for p in s.P:
            for v,w in enumerate(p):s.A[v,w]+=1;s.A[w,v]+=1
    def link(s,v,w,c):s.A[v,w]+=c;s.A[w,v]+=c
    def swap(s,a,i,j,plain=True):
        p=s.P[a];x,y=p[i],p[j]
        if i==j:return False
        for v,w,c in((i,x,-1),(j,y,-1),(i,y,1),(j,x,1)):s.link(v,w,c)
        if plain and (i==y or j==x or s.A[i,y]>1 or s.A[j,x]>1):
            for v,w,c in((i,x,1),(j,y,1),(i,y,-1),(j,x,-1)):s.link(v,w,c)
            return False
        p[i],p[j]=y,x;return True
def scramble(L,n,r,plain=True):
    g=Net(crystal(L))
    for _ in range(n):g.swap(r.integers(3),*r.integers(g.N,size=2),plain)
    return g
def wired(a):# one size, one seed: pinned and fully rewired
    L,seed=a;r=np.random.default_rng(seed);C=crystal(L);g=scramble(L,(1 if QUICK else 10)*3*L**3,r);kept=np.mean([p==q for p,q in zip(g.P,C)])
    return dict(side=L,kept=kept,longest=int(g.A.max()),pinned=[cost(C,.25),cost(C,1)],rewired=[cost(g.P,.25),cost(g.P,1)])
def convex(seed):# theorem: log f is convex in s for any wiring, doubled links and loops included
    r=np.random.default_rng(seed);w=[]
    for _ in range(5 if QUICK else 50):
        P=[r.permutation(48) for _ in range(3)] if r.random()<.5 else scramble(4,int(r.integers(1,400)),r,False).P
        s,u=r.normal(size=(2,3))*r.choice([.1,1,3]);w.append(np.log(f(P,s))/2+np.log(f(P,u))/2-np.log(f(P,(s+u)/2)))
    return w
def hunt(a):# rewire so as to make the shear as cheap as possible, in either direction of shear
    L,seed,start,plain=a;r=np.random.default_rng(seed);g=scramble(L,3*L**3*start,r,plain);h=lambda:f(g.P,sh(1))-f(g.P,sh(0));c=h();first=best=c;n=1500 if QUICK else 60000
    for k in range(n):
        T=3e-4*(1-k/n)**2+1e-9;b=r.integers(3);i,j=r.integers(g.N,size=2)
        if not g.swap(b,i,j,plain):continue
        d=h()
        if d<c or r.random()<np.exp((c-d)/T):c=d;best=min(best,c)
        else:g.swap(b,i,j,False)
    return dict(start='rewired' if start else 'crystal',plain=plain,first=first,best=best,last=c,triangles=int(np.trace(g.A@g.A@g.A)//6),most_links_between_two_sites=int(g.A.max()))
def bound(t,K):
    """Lower bound on f(t)-f(0) for every plain network at once, from K spectral moments that the labels alone fix. K=4 also needs no triangles.
    The certificate is a polynomial below (above) sqrt on the whole spectrum, checked exactly."""
    from scipy.optimize import linprog
    import sympy as sy
    def one(t,sign):
        a=np.exp(sh(t));s=a.sum();A=2*(a**2).sum();m=[1,2*s,4*s*s+A,8*s**3+6*s*A][:K];u=np.linspace(0,1,4001);X=4*s
        # maximize sum c_k m_k with sign*(sqrt(x)-p(x))>=0, in x=X u
        V=np.array([u**k for k in range(K)]).T;b=np.array([m[k]/X**k for k in range(K)])
        r=linprog(-sign*b,A_ub=sign*V,b_ub=sign*np.sqrt(u),bounds=[(None,None)]*K);c=r.x.copy();c[0]-=sign*2e-5
        y=sy.symbols('y');p=sy.Poly(sign*(y-sum(sy.Rational(float(c[k]))*y**(2*k) for k in range(K))),y)
        assert p.eval(0)>0 and p.count_roots(0,1)==0
        return float(c@b)*X**.5
    return one(t,1)-one(0,-1)
def native(w):# charts grown by the native law: which partners can each link ever have?
    sys.path.insert(0,str(here.parent/'common_clock'));import prepare as G
    q=w/'native';q.mkdir(exist_ok=True);G.compile_tools(q,'rest');G.prepare(q,512 if QUICK else 4096,4,OFFSET);out=[]
    for i in range(4):
        x=iter(list(map(int,(q/f'g{i}').read_text().split())));N,E,T,_=[next(x) for _ in range(4)];[next(x) for _ in range(N)]
        e=[[next(x) for _ in range(5)] for _ in range(E)];t=[[next(x) for _ in range(5)] for _ in range(T)];partners=np.ones(E,int);used=np.zeros(N,int)
        for a,b,l,r,_ in t:
            assert e[a][2]==e[b][2];partners[[a,b]]+=1
            for v in {*e[a][:2],*e[b][:2]}:used[v]+=1
        out.append(dict(sites=N,links=E,squares_that_can_swap=T,most_partners=int(partners.max()),links_with_two=float((partners==2).mean()),most_squares_per_site=int(used.max())))
    return out
OFFSET=7100
def heat(a):
    w,L,J,sweeps,local,start,seed=a;o=subprocess.check_output([str(w/'heat'),*map(str,(L,J,sweeps//(16 if QUICK else 1),local,start,seed))],text=True);return [list(map(float,l.split())) for l in o.splitlines()]
HEAT=[(L,J) for L in(12,16) for J in(2/7,.5,.75,1.,1.25,1.5,2.)]
def go(w):
    subprocess.run(['g++','-O3',here/'heat.cpp','-o',w/'heat'],check=True);out=dict(native=native(w))
    with ProcessPoolExecutor(4) as p:
        jobs=dict(hunt=p.map(hunt,[(4,SEED+100+i,i%2,i<4) for i in range(6)]),heat=p.map(heat,[(w,L,J,4096,1,0,SEED+200+i) for i,(L,J) in enumerate(HEAT)]),
                  wired=p.map(wired,[(L,SEED+10*L+k) for L in((4,6) if QUICK else (6,8,10,12)) for k in(range(3) if L<10 else range(1))]),convex=p.map(convex,range(SEED+300,SEED+308)))
        for k in jobs:out[k]=list(jobs[k]);print(k,flush=True)
    out['bound']={f'{t} {K}':bound(t,K) for t in(1,1.5,2) for K in(3,4)};(w/'raw.json').write_text(json.dumps(out,default=float))
def score(w):
    o=json.loads((w/'raw.json').read_text());g={}
    g['growth_law_cannot_flow']=dict(passed=all(r['most_partners']<=2 and r['most_squares_per_site']<=1 for r in o['native']),links_with_two=[r['links_with_two'] for r in o['native']])
    m=min(x for r in o['convex'] for x in r);g['theorem_holds']=dict(passed=m>=-1e-9,smallest=m,cases=sum(map(len,o['convex'])))
    R=[[a/b for a,b in zip(r['rewired'],r['pinned'])] for r in o['wired']];gap=[(2*r['rewired'][0]/.25**2/I)**.5 for r in o['wired']]
    g['rewiring_leaves_the_mass']=dict(passed=all(abs(x-1)<=.03 for r in R for x in r) and all(r['kept']<=.02 and r['longest']==1 for r in o['wired']),ratio=[min(min(r) for r in R),max(max(r) for r in R)],gap=[min(gap),max(gap)],gap_pinned=(2*o['wired'][-1]['pinned'][0]/.25**2/I)**.5,links_kept=max(r['kept'] for r in o['wired']))
    c=cost(crystal(4),1);h=[r['best']/c for r in o['hunt']];g['hunter_fails']=dict(passed=min(h[:4])>=.5,share_left=h[:4],triangles=[r['triangles'] for r in o['hunt'][:4]])
    b=o['bound'];g['proved_floor']=dict(passed=b['1 4']>=.08 and b['1.5 3']>=.15,**b)
    g['doubling_is_the_loophole']=dict(passed=max(r['best'] for r in o['hunt'][4:])<0 and min(r['most_links_between_two_sites'] for r in o['hunt'][4:])>=3,best=[r['best'] for r in o['hunt'][4:]],most=[r['most_links_between_two_sites'] for r in o['hunt'][4:]])
    H=list(zip(HEAT,o['heat']));z=[r[-1] for (L,J),r in H if J<.3];g['native_price_dissolves_space']=dict(passed=all(r[1]>=.9 and r[3]>=250 for r in z),broken=[r[1] for r in z],within_four_steps=[r[3] for r in z],crystal=129)
    fl=[(L,J,*x) for (L,J),r in H for x in r if x[2]<.5];g['heat_never_gives_flowing_space']=dict(passed=len(fl)>0 and min(x[3] for x in fl)>=.25,least_broken_while_flowing=min(x[3] for x in fl),ends=[[L,round(J,3),*r[-1][1:]] for (L,J),r in H])
    out=dict(gates=g,wired=o['wired'],hunt=o['hunt'],native=o['native'],heat=[dict(side=L,price=J,rows=r[::max(1,len(r)//12)]+[r[-1]]) for (L,J),r in H]);(here/'mirror.json').write_text(json.dumps(out,indent=1,default=float)+'\n')
    for k,v in g.items():print(k,'PASS' if v['passed'] else 'FAIL',json.dumps({a:b for a,b in v.items() if a!='passed'},default=float))
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();w.mkdir(parents=True,exist_ok=True);(go if sys.argv[2]=='run' else score)(w)
