"""Of the forces that a set of 16 allows, and that contain ours, which are balanced by a whole number of families? For WHERE_WE_STOP.md, section 6.    python which_forces.py     at once; writes which_forces.json
The 16 is the smallest spinor of SO(10). Found here by going through all sets of its roots that are closed under addition, contain the roots of SU(3)xSU(2), and by all ways to keep or drop the plain directions that commute."""
import os,json,itertools
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));roots=[tuple(int(x) for x in v) for v in itertools.product((-1,0,1),repeat=5) if sum(abs(x) for x in v)==2]
def close(s):# add roots until sums of two that are roots are inside, with their mirror images
    s=set(s)|{tuple(-x for x in r) for r in s};R=set(roots)
    while 1:
        n={tuple(a+b for a,b in zip(p,q)) for p in s for q in s}&R
        if n<=s:return frozenset(s)
        s|=n
ours=close([(1,-1,0,0,0),(0,1,-1,0,0),(0,0,0,1,-1)]);found={ours};todo=[ours]
while todo:
    s=todo.pop()
    for r in roots:
        if r not in s:
            t=close(s|{r})
            if t not in found:found.add(t);todo.append(t)
Y=np.array([-1/3,-1/3,-1/3,.5,.5]);O={}
for s in sorted(found,key=len):
    rank=np.linalg.matrix_rank(np.array(list(s)));hasY=np.linalg.matrix_rank(np.vstack([np.array(list(s)),Y]))==rank
    for extra in range(0 if hasY else 1,5-rank+1):d=len(s)+rank+extra;O.setdefault(str(d),0);O[str(d)]+=1
R={d:dict(ways=n,families=int(d)*4/16) for d,n in sorted(O.items(),key=lambda q:int(q[0]))};json.dump(R,open(f'{HERE}/which_forces.json','w'),indent=1);print(R)
