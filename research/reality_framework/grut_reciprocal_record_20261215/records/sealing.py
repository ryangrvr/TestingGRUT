"""Exact checks of SEALING.md. A few seconds. The law of RECORDS.md, with one thing added: every place is sealed at a rate of one, whatever it holds, and a blank one takes its place.
R is how often a place would pass on what it holds before it is sealed, if all its neighbours stayed blank."""
import itertools,random
import numpy as np
rnd=random.Random(5)
def life(n,R):# all places in contact: only the number of copies matters. Mean time to the loss of the last copy, from one and from many. Exact, from the ladder of steps up and down
    up=lambda m:R*m*(n-m)/(n-1);down=lambda m:m+R*m*(m-1)/(n-1);d=np.zeros(n+2);
    for m in range(n,0,-1):d[m]=(1+(up(m)*d[m+1] if m<n else 0))/down(m)# mean time from m copies to m - 1
    return d[1],d[1:n//2+1].sum()
def takes(n,R):# chance that one copy grows to a quarter of the places before it is lost
    up=lambda m:R*m*(n-m)/(n-1);down=lambda m:m+R*m*(m-1)/(n-1);top=n//4;q=1.;s=1.
    for m in range(1,top):q*=down(m)/up(m);s+=q
    return 1/s
print('mean life from many copies, in lifetimes of a place, everything in contact');sizes=(25,50,100,200,400)
for R in(.5,.9,1,1.1,1.5,2,4):print(f'  R = {R:<4}',' '.join(f'{life(n,R)[1]:10.3g}' for n in sizes),'  one copy takes:',round(takes(400,R),3),' expected',round(max(0,1-1/R),3))
# any network: with R at most one the number of copies cannot grow on average, and from one copy the mean life is at most n^... checked by solving the full chain
def exact(n,E,rate):
    S=[s for s in itertools.product((0,1),repeat=n) if any(s)];I={s:k for k,s in enumerate(S)};A=np.zeros((len(S),)*2)
    for s in S:
        k=I[s];jumps=[]
        for a,b in E:
            for i,j in((a,b),(b,a)):
                if s[j]:jumps.append((rate,s[:i]+(1-s[i],)+s[i+1:]))
        jumps+=[(1.,s[:i]+(0,)+s[i+1:]) for i in range(n) if s[i]]
        for r,t in jumps:
            A[k,k]+=r
            if any(t):A[k,I[t]]-=r
    return np.linalg.solve(A,np.ones(len(S)))[I[(1,)*n]]
for name,E in(('ring of 9',[(i,(i+1)%9) for i in range(9)]),('3 by 3 torus',[(3*a+b,3*((a+1)%3)+b) for a in range(3) for b in range(3)]+[(3*a+b,3*a+(b+1)%3) for a in range(3) for b in range(3)]),('all of 9',list(itertools.combinations(range(9),2)))):
    k=2*len(E)/9;H=sum(1/i for i in range(1,10));v=[exact(9,E,R/k) for R in(0,.5,1,2,4,8)];print(f'  {name:13s} R = 0, 0.5, 1, 2, 4, 8:',' '.join(f'{x:8.2f}' for x in v));assert abs(v[0]-H)<1e-9 and all(a<b for a,b in zip(v,v[1:]))
