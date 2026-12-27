"""Checks for COME_AND_GO.md: can contacts be made and undone with every place in balance?    python come_and_go.py      half a minute; writes come_and_go.json"""
import sys,os,json
import numpy as np
from itertools import product,combinations
from collections import Counter,defaultdict
HERE=os.path.dirname(os.path.abspath(__file__));sys.argv=['light.py','.','none'];sys.path.insert(0,HERE);import light as l
W3=lambda q:[tuple(sorted(q[:j]+q[j+1:])) for j in range(4)]
def fill(new,outer):# new cells, and what goes out through each wall of the old outline (+1 out of the cell that holds it): every way to set the walls between them in balance
    own=defaultdict(list)
    for i,q in enumerate(new):
        for t in W3(q):own[t].append(i)
    ins=[(t,o) for t,o in own.items() if len(o)==2];n=0;ways=[]
    for s in product((1,-1),repeat=len(ins)):
        b=[0]*len(new)
        for t,o in own.items():
            if len(o)==1:b[o[0]]+=outer[t]
        for v,(t,o) in zip(s,ins):b[o[0]]+=v;b[o[1]]-=v
        if not any(b):ways.append({t:v for v,(t,o) in zip(s,ins)})
    return ways
R={k:Counter() for k in('one cell to four','four to one','two to three','three to two')};S=[]
# every local case, exactly: all balanced outlines there can be
for name,old,new in(('one cell to four',[(0,1,2,3)],[(4,1,2,3),(0,4,2,3),(0,1,4,3),(0,1,2,4)]),('two to three',[(0,1,2,3),(0,1,2,4)],[(3,4,0,1),(3,4,1,2),(3,4,0,2)])):
    back={'one cell to four':'four to one','two to three':'three to two'}[name]
    for a,b,k in((old,new,name),(new,old,back)):
        a=[tuple(sorted(q)) for q in a];b=[tuple(sorted(q)) for q in b];c=Counter(t for q in a for t in W3(q));edge=[t for t in c if c[t]==1];assert sorted(edge)==sorted(t for t,m in Counter(t for q in b for t in W3(q)).items() if m==1)
        for s in product((1,-1),repeat=len(edge)):
            o=dict(zip(edge,s))
            if fill(a,o):R[k][len(fill(b,o))]+=len(fill(a,o))# an outline counts once for each way it can stand
Q={k:{f'{n} ways':c for n,c in sorted(v.items())} for k,v in R.items()}
# and on a whole space: how often is each step possible, for ways picked at random?
n,walls,rings=l.space(C:=l.sphere(320,5));C=[tuple(sorted(q)) for q in C];s=l.start(n,walls,3);own=defaultdict(list)
for i,q in enumerate(C):
    for t in W3(q):own[t].append(i)
sign={}
for t,(a,b) in own.items():pass
idx={frozenset((a,b)):[] for a,b in walls}
for i,(a,b) in enumerate(walls):idx[frozenset((a,b))].append(i)
out={}
for t,(a,b) in own.items():i=idx[frozenset((a,b))].pop();v=int(s[i]) if walls[i][0]==a else -int(s[i]);out[t,a]=v;out[t,b]=-v
assert all(sum(out[t,i] for t in W3(q))==0 for i,q in enumerate(C));links={frozenset(e) for q in C for e in combinations(q,2)};deg=Counter(frozenset(e) for q in C for e in combinations(q,2));T=Counter()
for t,(a,b) in own.items():
    x=next(v for v in C[a] if v not in t);y=next(v for v in C[b] if v not in t)
    if frozenset((x,y)) in links:continue
    new=[tuple(sorted((x,y,*e))) for e in combinations(t,2)];o={u:out[u,i] for i in(a,b) for u in W3(C[i]) if u!=t};T['two to three',len(fill(new,o))]+=1
round_=defaultdict(list)
for i,q in enumerate(C):
    for e in combinations(q,2):round_[frozenset(e)].append(i)
for e,c in round_.items():
    if len(c)!=3:continue
    v=sorted(set(sum((C[i] for i in c),()))-e)
    if tuple(v) in own:continue
    new=[tuple(sorted((*v,x))) for x in e];m=Counter(u for i in c for u in W3(C[i]));o={u:out[u,i] for i in c for u in W3(C[i]) if m[u]==1};T['three to two',len(fill(new,o))]+=1
Q['on a space of %d cells'%n]={f'{k}: {m} ways':c for (k,m),c in sorted(T.items())}
json.dump(Q,open(f'{HERE}/come_and_go.json','w'),indent=1);print(json.dumps(Q,indent=1))
