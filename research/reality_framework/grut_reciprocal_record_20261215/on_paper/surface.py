"""Checks for FROM_THE_BETWEEN.md: what does a part of the world share with the rest? Every way to give and receive, exactly, on small spaces.    python surface.py      a minute; writes surface.json"""
import sys,os,json,math
import numpy as np
from collections import defaultdict,Counter
HERE=os.path.dirname(os.path.abspath(__file__));sys.argv=['light.py','.','none'];sys.path.insert(0,HERE);import light as l
def all_ways(n,walls):# every way in which each cell gives twice and receives twice
    at=[[] for _ in range(n)]
    for i,(a,b) in enumerate(walls):at[a].append(i);at[b].append(i)
    order=[];seen=set();q=[0];done={0}
    for x in q:
        for i in at[x]:
            if i not in seen:seen.add(i);order.append(i)
            y=sum(walls[i])-x
            if y not in done:done.add(y);q.append(y)
    s=[0]*len(walls);give=[0]*n;take=[0]*n;out=[]
    def go(k):
        if k==len(order):out.append(tuple(s));return
        i=order[k];a,b=walls[i]
        for v in(1,-1):
            g,t=(a,b) if v>0 else (b,a)
            if give[g]<2 and take[t]<2:give[g]+=1;take[t]+=1;s[i]=v;go(k+1);give[g]-=1;take[t]-=1
    go(0);return np.array(out,np.int8)
H=lambda c:-sum(p*math.log2(p) for p in (np.array(list(c.values()))/sum(c.values())))
R=[]
for m,seed in((7,5),(8,3),(9,4),(9,11),(10,2)):
    n,walls,rings=l.space(l.sphere(m,seed))
    if n>24:continue
    W=all_ways(n,walls);nb=defaultdict(set)
    for a,b in walls:nb[a].add(b);nb[b].add(a)
    for size in(2,n//3,n//2):
        A={0};
        while len(A)<size:A.add(min((y for x in A for y in nb[x] if y not in A),key=lambda y:(-len(nb[y]&A),y)))
        cut=[i for i,(a,b) in enumerate(walls) if (a in A)!=(b in A)];ins=[i for i,(a,b) in enumerate(walls) if a in A and b in A];out=[i for i,(a,b) in enumerate(walls) if a not in A and b not in A]
        side=np.array([1 if walls[i][0] in A else -1 for i in cut]);total=set((W[:,cut]*side).sum(1).tolist());key=lambda ix:Counter(map(bytes,W[:,ix]));hc=H(key(cut));hin=H(key(cut+ins));hout=H(key(cut+out));hall=math.log2(len(W))
        # what the part and the rest know of each other, both seeing the surface; and what they still share once the surface is known
        shared=hin+hout-hall;beyond=(hin-hc)+(hout-hc)-(hall-hc)
        # the state that is all these ways at once: how strongly are the part and the rest tied? From the squares of the matrix between them
        i1={k:i for i,k in enumerate(key(cut+ins))};i2={k:i for i,k in enumerate(key(out))};tie=None
        if len(i1)*len(i2)<3e6:
            M=np.zeros((len(i1),len(i2)))
            for x,y in zip(map(bytes,W[:,cut+ins]),map(bytes,W[:,out])):M[i1[x],i2[y]]+=1
            e=np.linalg.svd(M/math.sqrt(len(W)),compute_uv=False)**2;e=e[e>1e-12];tie=float(-(e*np.log2(e)).sum())
        R.append(dict(cells=n,ways=len(W),cells_in_the_part=size,walls_between=len(cut),what_the_surface_adds_up_to=sorted(total),bits_on_the_surface=round(hc,4),bits_for_each_wall=round(hc/len(cut),4),shared_between_part_and_rest=round(shared,4),shared_beyond_the_surface=round(beyond,10),tie_of_the_state_that_is_all_ways_at_once=None if tie is None else round(tie,4)))
        print(R[-1],flush=True)
json.dump(R,open(f'{HERE}/surface.json','w'),indent=1)
