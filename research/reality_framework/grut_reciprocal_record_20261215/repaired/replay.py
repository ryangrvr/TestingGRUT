"""Worlds from the engine, replayed cell by cell on plain sets with none of its code.   world exact=4000000 dump=400000 ka=-3 kc=.1 eps=.01 target=150 | python replay.py"""
import sys
from itertools import combinations as C
n=bad=0;again=0
for l in sys.stdin:
    v=list(map(int,l.split()));W=[frozenset(v[i:i+5]) for i in range(0,len(v),5)];space=set();ever=set()
    for i,c in enumerate(W):
        walls={c-{x} for x in c};read=walls&space;new=walls-space;assert len(c)==5
        if i==0:assert not space
        elif i==len(W)-1:assert read==walls==space
        else:
            k=len(read);assert 1<=k<=4;face=frozenset.intersection(*read);assert len(face)==5-k and {w for w in space if face<=w}==read# all of space round that piece is read
            q=c-face;assert not any(q<=w for w in space)# what is written is not open
        for w in new:ever_=w in ever;again+=ever_;ever.add(w)
        space=space-read|new
        m={x for w in space for x in w};f=[{frozenset(s) for w in space for s in C(sorted(w),j)} for j in(2,3)];assert not space or (len(m)-len(f[0])+len(f[1])-len(space)==0 and 2*len(f[1])==4*len(space))
    assert not space;n+=1
print(n,'worlds replayed, the last with',len(W),'cells and',len(set().union(*W)),'sites; walls written again after being sealed:',again)
