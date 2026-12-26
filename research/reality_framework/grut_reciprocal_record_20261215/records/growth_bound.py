"""Checks of section 4 of COMBINED.md. If every allowed step is equally likely, a space of S cells gains at least 2 S cells in a unit of time on average. A few seconds."""
import os,sys,random
from itertools import combinations as C
import numpy as np
from scipy.spatial import ConvexHull
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,f'{HERE}/../shortcuts');import count
src=open(f'{HERE}/../on_paper/crowd_check.py').read();exec(src[src.index('def writings'):src.index('crowd=lambda')],G:=dict(C=C,defaultdict=__import__('collections').defaultdict));writings=G['writings']
def ways(s):
    a=[0]*5
    for k,_,_ in writings(s):a[k]+=1
    return a
rng=np.random.default_rng(3);sphere=lambda m:(lambda x:[frozenset(map(int,c)) for c in ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices])(rng.normal(size=(m,4)));S=[list(s) for s in count.shapes(7)]+[sphere(m) for m in(15,40,150)];rnd=random.Random(2);s=set(map(frozenset,C(range(5),4)))
for i in range(500):
    q=list(writings(s));k=rnd.choice(sorted({x[0] for x in q}));_,a,b=rnd.choice([x for x in q if x[0]==k]);s=(s-set(a))|set(b)
    if len(s)>5:S.append(list(s))
low=9
for s in S:
    n=len(s)
    if n==5:continue
    a=ways(s);assert a[1]==n and 2*a[3]+4*a[4]<=4*n/3+1e-9;r=(3*a[1]+a[2]-a[3]-3*a[4])/n;assert r>=2;low=min(low,r)
print(len(S),'spaces: S ways to write a site, and 2 x (ways to take a link) + 4 x (ways to seal a site) is at most 4 S/3. So the gain is at least 2 S. Smallest gain seen: %.2f S'%low)
