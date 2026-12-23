"""Written after the freeze. python after.py scratch: checks the two claims of DERIVATION.md away from the engine's own sampling. Writes after.json.
Identity: for small finished histories, the sum over orders of writing, in exact fractions, against an average over times drawn cell by cell, which uses no orders and compares only cells that share a wall.
Independence: two regions that never touch, run side by side in every possible interleaving, against the product of each alone."""
import sys,os,json,subprocess,random
from fractions import Fraction as Q
from collections import defaultdict
import math
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));OUT=sys.argv[1];os.makedirs(OUT,exist_ok=True)
open(f'{OUT}/dump.cpp','w').write(f'#include "{HERE}/write.cpp"\nstruct P{{~P(){{printf("world\\n");for(auto&c:C)for(int j=0;j<=D;j++)if(c.w>>j&1)printf("%d %d\\n",int(&c-&C[0]),c.n[j]);}}}} p;\n')
for d in(2,3,4):subprocess.run(['g++','-O2','-march=native','-std=c++17',f'-DD={d}','-o',f'{OUT}/dump{d}',f'{OUT}/dump.cpp'],check=True)
def history(D,n,seed):o=subprocess.run([f'{OUT}/dump{D}',f'target={n}','ka=-.5','kc=.6','clock=1','warm=300','sweeps=20','every=20','src=1','steps=80','eps=.05',f'seed={seed}'],capture_output=True,text=True,check=True).stdout.split('world\n')[1];return [tuple(map(int,l.split())) for l in o.splitlines()]
def orders(n,walls):# all orders, by the set of cells already written
    before=[0]*n
    for a,b in walls:before[b]|=1<<a
    f={0:Q(1)}
    for _ in range(n):
        g=defaultdict(Q)
        for S,v in f.items():
            for i in range(n):
                if not S>>i&1 and not before[i]&~S:N=S|1<<i;g[N]+=v/(sum(1 for a,b in walls if N>>a&1 and not N>>b&1) or 1)
        f=g
    return f[(1<<n)-1]
def times(n,walls,rng,batches=24,samples=1000000):# each cell takes its time from one neighbour it shares a wall with, later or earlier by a random wait of mean 1. Every other wall then weighs in with exp(-(read - written)), or 0 if read before written
    seen={0};tree=[]
    while len(seen)<n:
        a,b=max((x for x in walls if (x[0] in seen)!=(x[1] in seen)),key=lambda x:sum(1 for y in walls if (x[1] if x[0] in seen else x[0]) in y and (y[0] in seen or y[1] in seen)));tree.append((a,b));seen|={a,b}
    M=[]
    for _ in range(batches):
        t=np.zeros((n,samples));done={0};w=np.ones(samples)
        for a,b in tree:
            e=rng.exponential(1,samples)
            if a in done:t[b]=t[a]+e
            else:t[a]=t[b]-e
            done|={a,b}
        rest=list(walls)
        for x in tree:rest.remove(x)
        for a,b in rest:d=t[b]-t[a];w*=np.where(d>0,np.exp(-np.maximum(d,0)),0)
        M.append(w.mean())
    return float(np.mean(M)),float(np.std(M,ddof=1)/batches**.5)
R=dict(histories=[])
rng=np.random.default_rng(27124300);found=set()
for D,n in((2,6),(2,8),(3,6),(3,8),(4,7)):
    for s in range(1,9):
        w=history(D,n,27124300+10*D+s);N=1+max(max(x) for x in w)
        if N>10 or (D,N) in found:continue
        found.add((D,N));a=float(orders(N,w));b,e=times(N,w,rng);R['histories'].append(dict(D=D,cells=N,walls=len(w),by_orders=a,by_own_times=b,error=e))
# independence: a history is run side by side with another that it never touches, both between the same opening and closing. With the fair lot the joint weight is the product; with other lots it is not
def side(p,A,B):# A, B: lists of open walls after each writing in two chains that close. Sum over all ways to interleave them of the product of (open walls)^-p
    f={(0,0):1.}
    for i in range(len(A)):
        for j in range(len(B)):
            if (i,j)==(0,0):continue
            v=0
            for u,x in(((i-1,j),A[i]+B[j]),((i,j-1),A[i]+B[j])):
                if u in f:v+=f[u]*(x**-p if x else 1)
            f[i,j]=v
    return f[len(A)-1,len(B)-1]
random.seed(4);W=[]
for _ in range(200):
    c=lambda:[random.randint(2,9) for _ in range(random.randint(2,7))]+[0]
    A,B=c(),c();one=lambda X,p:math.prod(x**-p for x in X[1:-1]) if len(X)>2 else 1.
    W.append((A,B))
R['independence']={str(p):max(abs(side(p,A,B)*((A[0]+B[0])**-p)/(math.prod(x**-p for x in A[:-1])*math.prod(x**-p for x in B[:-1]))-1) for A,B in W) for p in(.9,1.,1.1)}
json.dump(R,open(f'{HERE}/after.json','w'),indent=1)
for x in R['histories']:print(x['D'],x['cells'],'by orders %.6g by own times %.6g +- %.2g, off by %.2f errors'%(x['by_orders'],x['by_own_times'],x['error'],(x['by_own_times']-x['by_orders'])/x['error']))
print('largest departure from independence in 200 random pairs of regions, by lot:',R['independence'])
