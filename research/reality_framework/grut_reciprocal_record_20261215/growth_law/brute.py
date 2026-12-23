"""Count every history of the smallest worlds by brute force, with none of the engine's code, and compare with how often the engine visits them."""
import itertools,subprocess,sys,math,numpy as np
from concurrent.futures import ProcessPoolExecutor as PP
def worlds(D,n):# all closed shapes with n sites reached from the smallest by local exchanges, up to renaming, for small n
    start=frozenset(frozenset(c) for c in itertools.combinations(range(D+2),D+1));seen={canon(start):start};todo=[start]
    while todo:
        T=todo.pop();V=set().union(*T)
        for P in {frozenset(p) for c in T for r in range(1,D+2) for p in itertools.combinations(sorted(c),r)}:
            star=[c for c in T if P<=c];k=D+2-len(P)
            if len(star)!=k:continue
            Q=frozenset().union(*star)-P if k>1 else frozenset([min(set(range(n+3))-V)])
            if len(Q)!=k or (k>1 and any(Q<=c for c in T)):continue
            N=(T-frozenset(star))|frozenset((P-{p})|Q for p in P)
            if len(set().union(*N))>n:continue
            key=canon(N)
            if key not in seen:seen[key]=N;todo.append(N)
    return list(seen.values())
def canon(T):V=sorted(set().union(*T));return min(tuple(sorted(tuple(sorted(p[V.index(v)] for v in c)) for c in T)) for p in itertools.permutations(range(len(V))))
def symmetries(T):V=sorted(set().union(*T));return sum(frozenset(frozenset(p[V.index(v)] for v in c) for c in T)==T for p in itertools.permutations(V))
COST=(0,1,1)# strength, form, most: of the inside clock
def lag_cost(l):p,form,most=COST;l=abs(l);return math.exp(-p*(l if form==1 else l*l)) if form<3 else float(l<=most)
def histories(T,D):# ways to choose a writer for every wall so that nothing is read before it is written and every smaller piece has one writer and one sealer
    C=[frozenset(c) for c in T];W=[(i,j,C[i]&C[j]) for i in range(len(C)) for j in range(i) if len(C[i]&C[j])==D];small=[frozenset(x) for r in range(0,D) for x in {frozenset(y) for c in C for y in itertools.combinations(sorted(c),r)}];n=0
    stars=[(x,[i for i in range(len(C)) if x<=C[i]]) for x in small];ring=[]
    if COST[0]:# every hinge: go once round it, listing the walls crossed and which way
        for h in {frozenset(y) for c in C for y in itertools.combinations(sorted(c),D-1)}:
            around=[b for b,(i,j,f) in enumerate(W) if h<=f];path=[];b=around[0];at=W[b][0]
            while True:
                other=W[b][1] if W[b][0]==at else W[b][0];path.append((b,at==W[b][0]));at=other;b=next(x for x in around if x!=b and at in W[x][:2])
                if b==around[0]:break
            assert len(path)==len(around);ring.append(path)
    for bits in range(1<<len(W)):
        r=[set() for _ in C];w=[set() for _ in C]# sites opposite the walls that a cell reads, and writes
        for b,(i,j,f) in enumerate(W):
            a,z=(i,j) if bits>>b&1 else (j,i);w[a]|=C[a]-f;r[z]|=C[z]-f
        if sum(not x for x in r)!=1 or sum(not x for x in w)!=1:continue
        if any(sum(r[i]<=x for i in s)!=1 or sum(w[i]<=x for i in s)!=1 for x,s in stars):continue
        left=set(range(len(C)));need={i:set() for i in left}
        for b,(i,j,f) in enumerate(W):a,z=(i,j) if bits>>b&1 else (j,i);need[z].add(a)
        while left:
            go=[i for i in left if not need[i]&left]
            if not go:break
            left-=set(go)
        if not left:
            q=1.
            for path in ring:q*=lag_cost(sum(1 if (bits>>b&1)==fwd else -1 for b,fwd in path))
            n+=q
    return n
def timed(T,D,once=True):# with a clock: every order in which the cells can be written, each stage weighted by one over the number of open walls
    C=[frozenset(c) for c in T];n=len(C);pieces=[{frozenset(y) for r in range(1,D+1) for y in itertools.combinations(sorted(c),r)} for c in C]
    f={0:1.}
    for _ in range(n):
        g={}
        for S,v in f.items():
            done=set().union(*[pieces[i] for i in range(n) if S>>i&1]) if S else set()
            for i in range(n):
                if S>>i&1:continue
                walls=[p for p in pieces[i] if len(p)==D];read=[p for p in walls if p in done]
                if once and S and not read:continue
                if once and len(read)==D+1 and bin(S).count('1')!=n-1:continue
                if once and any(p in done and not any(p<=w for w in read) for p in pieces[i]):continue# a piece already written that does not come with a wall being read
                N=S|1<<i;open_=sum(1 for a in range(n) if N>>a&1 for b in range(n) if not N>>b&1 and len(C[a]&C[b])==D);g[N]=g.get(N,0)+v/(open_ or 1)
        f=g
    return f.get((1<<n)-1,0.)
def one(a):T,D,clock=a;return len(set().union(*T)),len(T),(timed(T,D,clock==1) if clock else histories(T,D)),symmetries(T)
def engine(a):
    D,ka,kc,s,steps,exe,clock=a;o=subprocess.run([exe,f'ka={ka}',f'kc={kc}','eps=1e-12','target=1',f'exact={steps}',f'seed={s}',f'clock={int(clock>0)}',f'once={int(clock<2)}',f'pace={COST[0]}',f'form={COST[1]}',f'most={COST[2]}'],capture_output=True,text=True);assert not o.returncode,o.stderr
    return {tuple(map(int,l.split()[:2])):int(l.split()[2]) for l in o.stdout.splitlines()}
def compare(D,n,ka,kc,exe,clock=0,steps=15000000,seeds=range(27124401,27124409)):
    with PP(4) as p:
        L=list(p.map(one,[(T,D,clock) for T in worlds(D,n)]));H=list(p.map(engine,[(D,ka,kc,s,steps,exe,clock) for s in seeds]))
    w={}
    for a,b,h,s in L:w[a,b]=w.get((a,b),0)+h/s
    base=(D+2,D+2);out=[]
    for k in sorted(w):
        if k==base:continue
        r=np.array([h.get(k,0)/h[base] for h in H]);out.append(dict(sites=k[0],cells=k[1],shapes=sum(x[:2]==k for x in L),measured=float(r.mean()),error=float(r.std(ddof=1)/len(r)**.5),exact=w[k]/w[base]*math.exp(ka*(k[0]-base[0])-kc*(k[1]-base[1]))))
    return L,out
