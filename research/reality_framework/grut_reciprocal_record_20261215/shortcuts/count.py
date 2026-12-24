"""Every closed three-dimensional space (sphere) of at most 7 sites, found by hand-written moves on plain sets of cells, with its number of symmetries. Used to check typical.cpp."""
from itertools import combinations,permutations
from collections import Counter
from math import exp
def tidy(s):# one fixed name for each shape, and how many relabellings leave it alone. Sites are tried only in order of how many cells touch them
    v=sorted({x for c in s for x in c});d=Counter(x for c in s for x in c);groups={}
    for x in v:groups.setdefault(d[x],[]).append(x)
    best=None;same=0;keys=sorted(groups)
    def fill(i,order):
        nonlocal best,same
        if i==len(keys):
            m={x:k for k,x in enumerate(order)};t=tuple(sorted(tuple(sorted(m[x] for x in c)) for c in s))
            if best is None or t<best:best,same=t,1
            elif t==best:same+=1
            return
        for p in permutations(groups[keys[i]]):fill(i+1,order+list(p))
    fill(0,[]);return best,same
def moves(s,most):
    s=set(map(frozenset,s));v={x for c in s for x in c};links={frozenset(e) for c in s for e in combinations(c,2)};walls={frozenset(e) for c in s for e in combinations(c,3)}
    if len(v)<most:
        for c in s:yield (s-{c})|{frozenset(w)|{len(v)} for w in combinations(c,3)}
    for x in v:
        q=[c for c in s if x in c];r=frozenset().union(*q)-{x}
        if len(q)==4 and r not in s:yield (s-set(q))|{r}
    for w in walls:
        q=[c for c in s if w<c];e=frozenset().union(*q)-w
        if e not in links:yield (s-set(q))|{e|set(k) for k in combinations(w,2)}
    for e in links:
        q=[c for c in s if e<c];r=frozenset().union(*q)-e
        if len(q)==3 and r not in walls:yield (s-set(q))|{r|{x} for x in e}
def shapes(most=7):
    a=tidy([set(c) for c in combinations(range(5),4)]);seen={a[0]:a[1]};todo=[a[0]]
    while todo:
        for t in moves([set(c) for c in todo.pop()],most):
            k,n=tidy(t)
            if k not in seen:seen[k]=n;todo.append(k)
    return seen
def expected(mu,nu):
    w=Counter()
    for s,n in shapes().items():w[len({x for c in s for x in c}),len(s)]+=exp(-mu*len(s)-nu*len({x for c in s for x in c}))/n
    t=sum(w.values());return {k:v/t for k,v in sorted(w.items())}
if __name__=='__main__':
    q=shapes();print(len(q),'shapes',Counter((len({x for c in s for x in c}),len(s)) for s in q));print({k:round(v,5) for k,v in expected(.3,-1.5).items()})
