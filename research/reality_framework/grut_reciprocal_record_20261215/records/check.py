"""Exact checks of RECORDS.md. No world is grown. A few seconds.
Registers in contact. Each is blank or holds one of K contents. One law, the first write between neighbours: a register that holds c can write c into a blank neighbour, and can clear c from a neighbour that holds it. Nothing else happens."""
import itertools,random
from fractions import Fraction as F
import numpy as np
def graph(n,extra,rnd):# a connected network: a random tree and a few more contacts
    E={tuple(sorted((i,rnd.randrange(i)))) for i in range(1,n)}
    while len(E)<min(n-1+extra,n*(n-1)//2):E.add(tuple(sorted(rnd.sample(range(n),2))))
    return sorted(E)
def steps(s,E):# every step the law allows from a state
    for a,b in E:
        for i,j in((a,b),(b,a)):# j is the source, i the receiver
            if s[j] and s[i] in(0,s[j]):yield s[:i]+((s[j] if s[i]==0 else 0),)+s[i+1:]
rnd=random.Random(3);held=lambda s:frozenset(s)-{0}

# 1. What is held somewhere never changes: as a chain of steps, and as an operator that commutes with the quantum law
for K,n in((1,7),(2,5),(3,4)):
    for _ in range(6):
        E=graph(n,rnd.randrange(3),rnd);S=list(itertools.product(range(K+1),repeat=n));I={s:k for k,s in enumerate(S)};assert all(held(t)==held(s) and s in set(steps(t,E)) for s in S for t in steps(s,E))
        H=np.zeros((len(S),)*2)
        for a,b in E:
            for i,j in((a,b),(b,a)):
                g=rnd.uniform(.5,2)
                for s in S:
                    if s[j] and s[i]==0:t=s[:i]+(s[j],)+s[i+1:];H[I[s],I[t]]+=g;H[I[t],I[s]]+=g
        for c in range(1,K+1):P=np.array([float(c in s) for s in S]);assert np.allclose(H*P[None,:],H*P[:,None])
print('what is held somewhere never changes, whatever the network and the rates, classically and in quantum theory. Every step can be undone')

# 2. With one content every state but the blank one can be reached from every other
for n in range(2,9):
    E=graph(n,1,rnd);s=(1,)+(0,)*(n-1);seen={s};todo=[s]
    while todo:
        for t in steps(todo.pop(),E):
            if t not in seen:seen.add(t);todo.append(t)
    assert len(seen)==2**n-1
print('one content: all 2^n - 1 states with something written are connected, and the blank one stands alone')

# 3. A maker: something that can write c into register 0 when it is blank, and clear it from there, at a rate e, with no copy needed. So the record can be made, and it can be lost. How long does it last?
def life(n,K,E,e,rate):# mean time from the first copy to the loss of the last, by solving the linear equations. Each content has a maker of its own at register 0
    S=[s for s in itertools.product(range(K+1),repeat=n) if 1 in s];I={s:k for k,s in enumerate(S)};A=np.zeros((len(S),)*2)
    for s in S:
        k=I[s]
        for a,b in E:
            for i,j in((a,b),(b,a)):
                if s[j] and s[i] in(0,s[j]):t=s[:i]+((s[j] if s[i]==0 else 0),)+s[i+1:];A[k,k]+=rate[a,b];A[k,I[t]]-=rate[a,b]
        for c in range(1,K+1):
            if s[0] in(0,c):
                t=((c if s[0]==0 else 0),)+s[1:];A[k,k]+=e
                if t in I:A[k,I[t]]-=e
    T=np.linalg.solve(A,np.ones(len(S)));start=[s for s in S if s[0]==1 and 1 not in s[1:]];return float(np.mean([T[I[s]] for s in start])),T,I
for K,N in((1,(1,2,3,5,8)),(2,(1,2,4,6))):
    for n in N:
        E=graph(n,rnd.randrange(3),rnd) if n>1 else [];e=rnd.choice((.1,1.,3.));m,_,_=life(n,K,E,e,{x:rnd.uniform(.2,3) for x in E});want=K/e*((1+1/K)**n-1);assert abs(m/want-1)<1e-8,(n,K,m,want)
        print(f'  {K} content{"s" if K>1 else ""}, {n} registers: mean life {m*e:10.2f} makings, expected {want*e:10.2f}')
print('mean life = (K/e) ((1 + 1/K)^n - 1), whatever the network and the copying rates')

# 4. The mean hides two fates. On a ring, with the maker as fast as one contact: how often is a new record lost before it has filled a third of the ring, and how long does it last if not
def fates(n,e=1.):
    E=[(i,(i+1)%n) for i in range(n)];E=[tuple(sorted(x)) for x in E];S=[s for s in itertools.product((0,1),repeat=n)];I={s:k for k,s in enumerate(S)};A=np.zeros((len(S),)*2);b=np.zeros(len(S))
    for s in S:
        k=I[s];m=sum(s)
        if m==0 or 3*m>=n:A[k,k]=1;b[k]=m==0;continue
        for t in list(steps(s,E)):A[k,k]+=1;A[k,I[t]]-=1
        t=(1-s[0],)+s[1:];A[k,k]+=e;A[k,I[t]]-=e
    return np.linalg.solve(A,b)[I[(1,)+(0,)*(n-1)]]
print('lost before it has spread, on rings of 6, 8, 10 registers:',[round(float(fates(n)),3) for n in(6,8,10)])

# 5. How many different things can be kept, for how long
print('registers needed to keep each of K things for 10^12 makings:',{K:int(np.ceil(np.log(1e12/K+1)/np.log(1+1/K))) for K in(1,2,10,100)})
