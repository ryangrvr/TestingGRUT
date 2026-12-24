"""Two statements in DRAFT.md, checked on every closed three-dimensional space with at most 7 sites. The list and the moves are those of ../shortcuts/count.py.
1. Every writing can be undone by exactly one writing. So with equal chances, going from space A to space B is as likely as going back, once each space is counted once for each way of naming its sites.
2. So a history and its reverse differ in chance only through the two spaces at their ends."""
import os,sys
from collections import Counter
from fractions import Fraction as Q
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','shortcuts'))
import count
most=7;sym=count.shapes(most);ways={a:Counter(count.tidy(b)[0] for b in count.moves([set(c) for c in a],most)) for a in sym}
pairs=[(a,b) for a in sym for b in ways[a]];assert all(Q(ways[a][b],sym[a])==Q(ways[b][a],sym[b]) for a,b in pairs)
print(len(sym),'spaces,',len(pairs),'ways from one kind to another: each balanced exactly by its reverse')
import random
random.seed(1);R={a:sum(w.values()) for a,w in ways.items()};n=0
for _ in range(2000):# rates: every allowed writing happens at rate one, so a space with R writings waits 1/R on average. The waiting terms are the same in both directions, so only the numbers of ways are left
    a=random.choice(list(sym));path=[a]
    for _ in range(12):path.append(random.choices(*zip(*ways[path[-1]].items()))[0])
    there=back=Q(1)
    for x,y in zip(path,path[1:]):there*=ways[x][y];back*=ways[y][x]
    assert there/back==Q(sym[path[0]],sym[path[-1]]);n+=1
print(n,'random histories of 12 writings: chance forward over chance backward depends on the two ends alone, exactly')
