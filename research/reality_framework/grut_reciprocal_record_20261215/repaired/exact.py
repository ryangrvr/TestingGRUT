"""The smallest worlds under the repaired rule, counted exactly with none of the engine's code: a piece may not be written again while it is open.
A world is a walk from the space of one cell (5 cells, 5 sites) back to it, one exchange at a time, and one last cell. Each stage with S open walls weighs 1/S.
Every space is kept as a plain set of cells, so what is open is just what is there. Uses the hand-written moves of ../shortcuts/count.py.
python exact.py most            the weight of all worlds with up to `most` cells, by sites and cells"""
import os,sys
from collections import Counter,defaultdict
from fractions import Fraction as Q
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,f'{HERE}/../shortcuts')
import count
def worlds(most):
    first=count.tidy([set(c) for c in __import__('itertools').combinations(range(5),4)])[0];next_={}
    def step(a):
        if a not in next_:
            m=len({x for c in a for x in c});q=Counter()
            for b in count.moves([set(c) for c in a],99):k,_=count.tidy(b);q[k,len({x for c in k for x in c})>m]+=1
            next_[a]=q
        return next_[a]
    # sums over walks out from the first space, by length and by sites written. A walk of n steps out and one back meet in the middle, so spaces are only needed half way
    half=(most-2+1)//2;out=[defaultdict(Q)];out[0][first,0]=Q(1,5)
    for _ in range(half):
        new=defaultdict(Q)
        for (a,w),v in out[-1].items():
            for (b,up),n in step(a).items():new[b,w+up]+=v*n/len(b)
        out.append(new)
    sym={a:count.tidy([set(c) for c in a])[1] for o in out for a,_ in o};Z=defaultdict(Q)
    for i in range(half+1):# the walk back, read backwards, is a walk out: ways from a to b, times the symmetries of b, is the same both ways round
        for j in (i,i-1):
            if j<0 or i+j+2>most:continue
            B=defaultdict(list)
            for (a,w),v in out[j].items():B[a].append((w,v))
            for (a,w),v in out[i].items():
                m=len({x for c in a for x in c})
                for w2,v2 in B.get(a,()):# the way back writes as many sites as the way out seals. Its weight has the stage of a once more, so that is taken out
                    Z[5+w+(w2-(m-5)),i+j+2]+=v*v2*len(a)*Q(sym[a],sym[first])
    return {k:v/sym[first] for k,v in Z.items()}
def slow(most):# the same by following every walk to its end
    first=frozenset(map(frozenset,__import__('itertools').combinations(range(5),4)));Z=defaultdict(Q)
    def go(s,n,new,v):
        if count.tidy([set(c) for c in s])[0]==F and n+1<=most:Z[5+new,n+1]+=v
        if n+1>=most:return
        m=len({x for c in s for x in c})
        for b in count.moves([set(c) for c in s],99):b=[set(c) for c in b];names={x:i for i,x in enumerate(sorted({x for c in b for x in c}))};b=[{names[x] for x in c} for c in b];go(b,n+1,new+(len(names)>m),v/len(b))
    F=count.tidy([set(c) for c in first])[0];go([set(c) for c in first],1,0,Q(1,5));return {k:v/120 for k,v in Z.items()}
if __name__=='__main__':
    most=int(sys.argv[1]);w=worlds(most)
    if most<=6:assert w==slow(most),'the two counts differ'
    for k in sorted(w,key=lambda k:k[::-1]):print(*k,float(w[k]))
