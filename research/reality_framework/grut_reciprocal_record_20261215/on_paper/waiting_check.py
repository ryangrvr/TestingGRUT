"""Small exact checks of WAITING.md. No world is grown by the rule and nothing is scored. A few seconds."""
import os,sys,random
from itertools import combinations as C
from collections import Counter
import numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','shortcuts'))
import count

# 1. The smallest slot: (0, blank), (1, blank), (1, written). A constant law with an extra energy e for the written state
best={}
for e in(0,.5,1,2,4):
    H=np.array([[0,0,0],[0,0,1],[0,1,e]],float);v,U=np.linalg.eigh(H);t=np.linspace(0,20*np.pi,200001);amp=(U[2]*U[1])@np.exp(-1j*np.outer(v,t));best[e]=float((abs(amp)**2).max());assert abs(best[e]-4/(4+e*e))<1e-6
print('best chance of a write in the smallest slot, for an extra energy of the written state in units of the rate:',{k:round(v,4) for k,v in best.items()})

# 2. What a space holds: S walls, 2 S triangles, S + V links, V sites, and every one of them lies on an open wall
for s in count.shapes(7):
    n=[len({frozenset(x) for c in s for x in C(c,k)}) for k in(1,2,3)];V=n[0];S=len(s);assert n==[V,S+V,2*S]
print('S walls, 2 S triangles, S + V links and V sites in all 8 spaces of at most 7 sites')

# 3. In a closed world of five-site cells every wall has two cells. Links, triangles and sites have no fixed number
def world(n,seed):# made by moves that know nothing of writing, as in check.py
    rnd=random.Random(seed);W={frozenset(x) for x in C(range(6),5)};new=6
    for _ in range(n):
        c=rnd.choice(sorted(W,key=sorted));k=rnd.randint(0,4)
        if k==0:W=W-{c}|{c-{v}|{new} for v in c};new+=1;continue
        face=frozenset(rnd.sample(sorted(c),5-k));star=[x for x in W if face<=x];ring=frozenset().union(*star)-face
        if len(star)==len(ring)==k+1 and not any(ring<=x for x in W):W=W-set(star)|{(ring|face)-{v} for v in face}
    return W
seen={k:set() for k in(1,2,3,4)}
for s in range(10):
    W=world(120,s)
    for k in seen:seen[k]|=set(Counter(frozenset(x) for c in W for x in C(sorted(c),k)).values())
assert seen[4]=={2} and all(len(seen[k])>3 for k in(1,2,3));print('cells around a piece in 10 worlds: wall',seen[4],'| triangle',min(seen[3]),'to',max(seen[3]),'| link',min(seen[2]),'to',max(seen[2]),'| site',min(seen[1]),'to',max(seen[1]))

# 4. Parts that do not touch are independent for any cost that adds up over them. Two regions, any order of closing
rng=np.random.default_rng(1)
for _ in range(1000):
    k=rng.uniform(0,5);x,y=(rng.integers(5,50)+k*rng.integers(5,20) for _ in(0,1));assert abs(1/(x+y)*(1/x+1/y)-1/(x*y))<1e-12
print('independent for S + k V with every k tried')

# 5. The ratio of site cost to wall cost for each choice of what waits. Costs: site, link, triangle, wall
for name,(v,l,t,w) in {'walls':(0,0,0,1),'every piece alike':(1,1,1,1),'walls and sites':(1,0,0,1),'links':(0,1,0,0),'triangles':(0,0,1,0)}.items():print(f'  {name:18s} {w+2*t+l} S + {v+l} V   ratio {(v+l)/(w+2*t+l)}')
