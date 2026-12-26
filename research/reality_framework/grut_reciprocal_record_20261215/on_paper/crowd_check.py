"""Exact checks of CROWD.md. No world is grown and nothing is scored. A few seconds."""
import os,sys,random
from itertools import combinations as C
from collections import Counter,defaultdict
import numpy as np
from scipy.spatial import ConvexHull
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','shortcuts'))
import count
def writings(s):# every allowed writing in a space under the repaired rule: how many walls it reads, the walls it reads, the walls it writes
    s=set(map(frozenset,s));v={x for c in s for x in c};at=defaultdict(set);[at[frozenset(e)].add(c) for c in s for k in(1,2,3) for e in C(c,k)];new=max(v)+1
    for c in s:yield 1,{c},{frozenset(w)|{new} for w in C(c,3)}
    for t,q in at.items():
        if len(t)==3:
            e=frozenset().union(*q)-t
            if e not in at:yield 2,q,{e|set(k) for k in C(t,2)}
        if len(t)==2 and len(q)==3:
            r=frozenset().union(*q)-t
            if r not in at:yield 3,q,{r|{x} for x in t}
        if len(t)==1 and len(q)==4:
            r=frozenset().union(*q)-t
            if r not in s:yield 4,q,{r}
crowd=lambda s:Counter(x for c in s for x in c)

# 1. What one writing does to the crowd at a site it touches, and how many ways there are to gain and to lose
def cyclic(n):# the four-dimensional cyclic polytope: every site is linked to every other (Gale's evenness rule)
    out=[]
    for c in C(range(n),4):
        o=[x for x in range(n) if x not in c]
        if all(sum(a<x<b for x in c)%2==0 for a,b in zip(o,o[1:])):out.append(frozenset(c))
    return out
def shuffled(n,seed):# a space reached by n allowed writings taken at random, any space will do
    rnd=random.Random(seed);s=set(map(frozenset,C(range(5),4)))
    for _ in range(n):
        q=list(writings(s));k=rnd.choice(sorted({x[0] for x in q}));_,a,b=rnd.choice([x for x in q if x[0]==k]);s=(s-set(a))|set(b)
    return s
rng=np.random.default_rng(4)
def sphere(m):x=rng.normal(size=(m,4));return [frozenset(map(int,c)) for c in ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices]
some=[list(map(frozenset,s)) for s in count.shapes(7)]+[cyclic(n) for n in(6,8,11,14)]+[sphere(m) for m in(15,40,120)]+[shuffled(250,s) for s in range(12)];seen=Counter();worst=0;ratio=[]
for s in some:
    m=crowd(s);V=len(m);S=len(s);gain=Counter();lose=Counter();q=list(writings(s))
    for k,a,b in q:
        d=crowd(b);d.subtract(crowd(a))
        for v in {x for c in a for x in c}:
            if v in crowd(b):seen[k,d[v]]+=1;gain[v]+=d[v]>0;lose[v]+=d[v]<0
            else:assert k==4 and m[v]==4;seen[k,'sealed']+=1
    links=Counter(x for e in {frozenset(e) for c in s for e in C(c,2)} for x in e)
    for v in m:
        assert links[v]==m[v]//2+2 and m[v]%2==0 and m[v]<=2*V-6           # as many neighbours as that, all different. So a crowd needs sites
        assert m[v]<=gain[v]<=2*m[v]                                       # ways to gain
        if m[v]>4:assert lose[v]<=m[v]/3;ratio.append(gain[v]/m[v])          # ways to lose
    assert sum(x*x for x in m.values())/(4*S)>=4*S/V-1e-9
print('changes of the crowd at a site, by the number of walls read:',sorted((k,d) for k,d in seen if d!='sealed'))
print(len(some),'spaces: a site with m cells has m/2 + 2 neighbours, so m is at most 2V - 6. It has m to 2m ways to gain and at most m/3 to lose')
for n in(6,8,11,14):s=cyclic(n);assert len(s)==n*(n-3)//2 and set(crowd(s).values())=={2*n-6}
print('the largest crowd, 2V - 6, is reached at every site at once in spaces where all sites are linked')

# 2. The balance for one marked site, exactly, over all spaces of at most 7 sites
most=7;sym=count.shapes(most);K=list(sym);I={a:i for i,a in enumerate(K)};N=len(K);M=np.zeros((N,N));moves=[]
for a in K:
    m=crowd(a)
    for k,r,w in writings(a):
        b=(set(map(frozenset,a))-set(r))|set(w);n=crowd(b)
        if len(n)>most:continue
        j=I[count.tidy([set(c) for c in b])[0]];M[j,I[a]]+=1;moves.append((I[a],j,Counter((m[v],n[v]) for v in set(m)&set(n)),sum(v not in n for v in m),sum(v not in m for v in n)))
same=np.array([sym[a] for a in K],float);size=np.array([len(a) for a in K],float);Q=M*np.sqrt(same[:,None]/same[None,:]);assert np.allclose(Q,Q.T)
o=int(np.argmin(size));g=.9/np.max(np.linalg.eigvalsh(Q/np.sqrt(np.outer(size,size))));psi=np.linalg.inv(np.diag(size)-g*Q)[:,o];flow=Counter();born=dies=0
for i,j,c,gone,new in moves:
    f=psi[i]**2*g*np.sqrt(same[j]/same[i])*psi[j]/psi[i];born+=f*new;dies+=f*gone
    for (x,y),n in c.items():flow[x,y]+=f*n
for (x,y),f in flow.items():assert abs(f-flow[y,x])<1e-9*f
assert abs(born-dies)<1e-9*born
print('marked site: every step from m to m + 2 happens as often as the step back, and sites are written as often as they are sealed. Exact on all',N,'spaces')

# 3. Spaces built only by writing new sites into walls, each counted once: random trees in which a wall is split into four. A wall at a site leaves three at that site
def stacked(n,seed):
    r=np.random.default_rng(seed);x=np.array([3]*n+[-1]*(3*n+1));r.shuffle(x);c=np.cumsum(x);i=int(np.argmin(c));x=np.r_[x[i+1:],x[:i+1]]   # cycle lemma: a uniform tree with n splits
    m=Counter();stack=[(0,1,2,3)];new=4
    for a in x:
        w=stack.pop()
        if a==3:stack+=[tuple(new if j==i else w[j] for j in range(4)) for i in range(4)];new+=1
        else:m.update(w)
    q=np.array([m[v] for v in range(4,new)],float);return q.mean(),(q*q).sum()/q.sum()
L=3;two=(.75+.25*6*L*L)/(1-.75);mean=4*L;print('spaces built only by adding sites: mean crowd',mean,'and as a cell sees it',(4*(two-L*L)+mean**2)/mean,'at every large size. Random trees with 1,000, 10,000 and 100,000 sites:',[round(np.mean([stacked(n,s)[1] for s in range(k)]),1) for n,k in((1000,60),(10000,20),(100000,4))])
