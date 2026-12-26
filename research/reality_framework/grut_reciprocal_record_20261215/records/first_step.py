"""Exact checks of FIRST_STEP.md. A few seconds. Places in contact, each blank (0) or holding (1)."""
import itertools,random
from fractions import Fraction as F
from math import comb
import numpy as np
rnd=random.Random(11)
# 1. Every law for two places in contact whose steps can all be undone and which treats the two alike
KIND={'one of two blanks starts (00-10)':[('00','10'),('00','01')],'both blanks start together (00-11)':[('00','11')],'copying and clearing (10-11)':[('10','11'),('01','11')],'moving (10-01)':[('10','01')]}
print('every law for two places, by the steps it has: does a blank world start, can everything be lost, can a single copy be lost')
for k in range(5):
    for law in itertools.combinations(KIND,k):
        E=[e for a in law for e in KIND[a]];N={s:{b if a==s else a for a,b in E if s in(a,b)} for s in('00','10','01','11')};reach={'11'};todo=['11']
        while todo:
            for t in N[todo.pop()]:
                if t not in reach:reach.add(t);todo.append(t)
        starts=bool(N['00']);lost=any('00' in N[s] for s in('10','01','11'));alone='00' in N['10'];assert starts==lost and alone==('one of two blanks starts (00-10)' in law)
        if 'copying and clearing (10-11)' in law:print('  ',' + '.join(law),'| starts',starts,'| can be lost',lost,'| a single copy can be lost',alone)
def graph(n,extra):
    E={tuple(sorted((i,rnd.randrange(i)))) for i in range(1,n)}
    while len(E)<min(n-1+extra,n*(n-1)//2):E.add(tuple(sorted(rnd.sample(range(n),2))))
    return sorted(E)
def solve(S,step,blank):# mean time a written stretch lasts, starting where a blank world leads to
    I={s:i for i,s in enumerate(x for x in S if x!=blank)};A=np.zeros((len(I),)*2);b=np.ones(len(I))
    for s,i in I.items():
        for t,r in step(s):
            A[i,i]+=r
            if t!=blank:A[i,I[t]]-=r
    T=np.linalg.solve(A,b);out=[(I[t],r) for t,r in step(blank)];rate=sum(r for _,r in out);return sum(T[i]*r for i,r in out)/rate,rate
# 2. Holding only: with the step 00 <-> 11 at each contact, at a rate e. A single copy can never be lost, and a written stretch lasts (2^n - 1)/(L e), with L contacts
for n in(2,3,4,6,8):
    E=graph(n,rnd.randrange(3));e=rnd.choice((.01,.1,1.));g={x:rnd.uniform(.3,3) for x in E}
    def step(s):
        for a,b in E:
            for i,j in((a,b),(b,a)):
                if s[j]:yield s[:i]+(1-s[i],)+s[i+1:],g[a,b]
            if s[a]==s[b]:t=list(s);t[a]=t[b]=1-s[a];yield tuple(t),e
    S=list(itertools.product((0,1),repeat=n));assert all(sum(t)>0 for s in S if sum(s)==1 for t,_ in step(s));m,r=solve(S,step,(0,)*n);assert abs(r-e*len(E))<1e-12 and abs(m/((2**n-1)/(e*len(E)))-1)<1e-9
print('holding only: blank for 1/(L e) on average, then written for (2^n - 1)/(L e). A single copy is never lost')
# 3. Keeping the source. A place that holds points to the neighbour it had it from. In the first step the two point to each other. A place is cleared by the one it points to, if nobody points to it, and two that point to each other can go blank together if nobody else points to them
def sourced(n,E,e,g):
    def step(s):# s[i]: -1 blank, else the place it points to
        told=[sum(s[j]==i for j in range(n)) for i in range(n)]
        for a,b in E:
            for i,j in((a,b),(b,a)):
                if s[i]<0 and s[j]>=0:yield s[:i]+(j,)+s[i+1:],g[a,b]
                if s[i]==j and told[i]==0:yield s[:i]+(-1,)+s[i+1:],g[a,b]
            if s[a]<0 and s[b]<0:t=list(s);t[a],t[b]=b,a;yield tuple(t),e
            if s[a]==b and s[b]==a and told[a]==told[b]==1:t=list(s);t[a]=t[b]=-1;yield tuple(t),e
    blank=(-1,)*n;S={blank};todo=[blank]
    while todo:
        for t,_ in step(todo.pop()):
            if t not in S:S.add(t);todo.append(t)
    return S,step,blank
rows=[]
for n in(2,3,4,5,6):
    E=list(itertools.combinations(range(n),2));e=rnd.choice((.05,1.));g={x:rnd.uniform(.3,3) for x in E};S,step,blank=sourced(n,E,e,g)
    for s in S:
        for t,r in step(s):assert any(u==s and abs(q-r)<1e-12 for u,q in step(t))# every step can be undone, at the same rate
        for c in range(n):# nobody is without a source: following the pointers always ends in two that point to each other
            if s[c]>=0:
                x=c
                for _ in range(n):x=s[x]
                assert s[s[x]]==x
        assert sum(x>=0 for x in s)!=1
    if len(S)<3000:m,r=solve(S,step,blank);assert abs(m/((len(S)-1)/(e*len(E)))-1)<1e-9
    rows.append((n,2**n-1,len(S)-1))
print('keeping the source, all in contact. Places, written states when only holding, written states with sources:',rows);print('a written stretch lasts (written states)/(L e) in both. And every place has a source: the first two have each other')
# 4. Quantum: the share of time a world that starts blank is blank again, on average over all times
for n in(2,4,6,8):
    E=graph(n,2);S=list(itertools.product((0,1),repeat=n));I={s:i for i,s in enumerate(S)};H=np.zeros((2**n,)*2)
    for s in S:
        for a,b in E:
            for i,j in((a,b),(b,a)):
                if s[j]:H[I[s],I[s[:i]+(1-s[i],)+s[i+1:]]]+=1
            if s[a]==s[b]:t=list(s);t[a]=t[b]=1-s[a];H[I[s],I[tuple(t)]]+=1
    assert np.allclose(H,H.T);w,U=np.linalg.eigh(H);w=np.round(w,8);p=0
    for x in set(w):p+=(U[0,w==x]**2).sum()**2
    print(f'  quantum, {n} places: blank {100*p:.2f}% of the time, against {100/2**n:.2f}% if all states were equally common')
