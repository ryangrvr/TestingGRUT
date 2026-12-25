"""Exact checks of GROWTH.md. No world is grown and nothing is scored. About half a minute."""
import os,sys
from collections import Counter,defaultdict
from math import log,pi
import numpy as np
from scipy.spatial import ConvexHull
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','shortcuts'))
import count

# 1. The balance for the size of space, on every closed space of at most 7 sites
most=7;sym=count.shapes(most);K=list(sym);I={a:i for i,a in enumerate(K)};N=len(K);ways=np.zeros((N,N))
for a in K:
    for b,n in Counter(count.tidy(b)[0] for b in count.moves([set(c) for c in a],most)).items():ways[I[a],I[b]]=n
size=np.array([len(a) for a in K],float);same=np.array([sym[a] for a in K],float);M=ways.T*np.sqrt(same[:,None]/same[None,:]);assert np.allclose(M,M.T)
o=int(np.argmin(size));g=.9/np.max(np.linalg.eigvalsh(M/np.sqrt(np.outer(size,size))));psi=np.linalg.inv(np.diag(size)-g*M)[:,o]
rate=g*M*psi[None,:]/psi[:,None]# how fast a space at hand turns into another, in worlds that finish
away=rate.sum(1);assert np.allclose(np.delete(away,o),np.delete(size,o))# one writing for each open wall in each round
spent=psi**2;flow=spent[:,None]*rate;assert np.allclose(flow,flow.T)# as often one way as back
P={s:spent[size==s].sum() for s in sorted(set(size))};out={s:flow[size==s].sum() for s in P};assert all(abs(P[s]*s-out[s])<1e-9*out[s] for s in P if s!=5)
step={int(abs(size[i]-size[j])) for i in range(N) for j in range(N) if M[i,j]};assert step=={1,3}
print(N,'spaces: in every round each open wall is used once, each writing changes the size by 1 or 3, and each change happens as often as its reverse')
by=defaultdict(set)
for i in range(N):by[int(size[i])].add(tuple(int(ways[i,size==size[i]+d].sum()) for d in(3,1,-1,-3)))
print('ways to change the size by +3, +1, -1, -3, for each size (at most 7 sites):',{s:sorted(v) for s,v in sorted(by.items())})
assert any(len(v)>1 for v in by.values());print('spaces of one size differ, so with five-site cells the size alone does not fix the balance')

# 2. Cells of three sites. Space is a ring of S links. Every wall can take a new site, and every site can be sealed if S > 3
def ring(s):
    links={frozenset((i,(i+1)%s)) for i in range(s)};up=len(links);down=0
    for v in range(s):
        a,b=(v-1)%s,(v+1)%s;down+=frozenset((a,b)) not in links
    return up,down
assert all(ring(s)==(s,s if s>3 else 0) for s in range(3,60));print('three-site cells: S ways up and S ways down for every ring of S > 3 links. Each writing is a fair coin')

# 3. The law for the size alone: each writing is a fair step of 1, and each stage of S walls costs S + c S^p in place of S. Solved exactly for every N by recursion
def law(p,c,n,top):
    s=np.arange(top+2,dtype=float);keep=np.zeros(top+2);keep[3:top+1]=1;e=s.copy();e[3:]+=c*s[3:]**p if c else 0;f=np.zeros(top+2);f[3:top+1]=s[3:top+1]/e[3:top+1];t=np.zeros(top+2);t[3:top+1]=1/e[3:top+1]
    w=np.zeros(top+2);w[3]=1;d=np.zeros(top+2);logs=0;out={}
    for i in range(1,n+1):
        d=(d+w*t)*f;w=w*f;w2=np.zeros(top+2);d2=np.zeros(top+2);w2[1:-1]=.5*(w[:-2]+w[2:]);d2[1:-1]=.5*(d[:-2]+d[2:]);w,d=w2*keep,d2*keep
        if i%256==0:m=w.max();w/=m;d/=m;logs+=log(m)
        if i in marks:out[i]=(d[3]/w[3],log(w[3])+logs)
    assert w[-3]<1e-6*w.max();return out
marks=[2**k for k in range(8,17)];q=lambda a,b:log(b/a)/log(2)
print('power of the duration at each doubling of N, from',marks[0],'to',marks[-1])
for name,p,c,top,want in(('nothing steers',0,0,2600,1/2),('cost S^0',0,1,9000,1/3),('cost S^(1/3)',1/3,1,24000,1/4)):
    r=law(p,c,marks[-1],top);D=[r[m][0] for m in marks];short=[-r[m][1] for m in marks]
    print(f'  {name:15s} expected {want:.3f}:',[round(q(a,b),3) for a,b in zip(D,D[1:])],'| shortfall of worlds:',[round(x,1) for x in short],'power',[round(q(b-a,d-b),3) for a,b,d in zip(short,short[1:],short[2:])][-3:] if c else 'grows like',round((short[-1]-short[-2])/log(2),2) if not c else '')

# 4. Open sites in ordinary space: random points on a round three-dimensional sphere, joined to their neighbours. Known for flat space: 24 pi^2 / 35 cells for each site
nu=35/(24*pi**2);rng=np.random.default_rng(5);rows=[]
for m,k in((80,400),(160,200),(320,100),(640,60),(1280,30),(2560,12),(5120,6)):
    c=[len(ConvexHull((x:=rng.normal(size=(m,4)))/np.linalg.norm(x,axis=1)[:,None]).simplices) for _ in range(k)];s=np.mean(c);e=np.std(c,ddof=1)/k**.5*nu;rows.append((m,s,m-nu*s,e))
print('ordinary space: sites, cells, sites beyond the flat share of',round(nu,4),'per cell, that number over S^(1/3)');[print(f'  {m:5d} {s:9.1f} {x:6.2f} +- {e:.2f}   {x/s**(1/3):.3f}') for m,s,x,e in rows]
print('power of the surplus:',[round(log(b[2]/a[2])/log(b[1]/a[1]),3) for a,b in zip(rows,rows[1:])])
