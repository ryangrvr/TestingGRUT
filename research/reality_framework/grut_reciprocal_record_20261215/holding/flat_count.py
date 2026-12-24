"""Every labelled sphere of triangles with a few sites, found by swapping links on plain sets, and how often each list of links per site occurs. Used to check flat.cpp."""
from itertools import combinations
from collections import Counter
def start(p):return frozenset(frozenset((h,i,2+(i-1)%(p-2))) for i in range(2,p) for h in(0,1))# two sites joined to every site of a ring
def lists(p):
    s=start(p);seen={s};todo=[s];h=Counter()
    while todo:
        T=todo.pop();links={frozenset(e) for t in T for e in combinations(t,2)};h[tuple(sorted(Counter(x for t in T for x in t).values()))]+=1
        for e in links:
            q=[t for t in T if e<t];new=frozenset().union(*q)-e
            if new not in links:
                a=T-set(q)|{new|{x} for x in e}
                if a not in seen:seen.add(a);todo.append(a)
    return h
