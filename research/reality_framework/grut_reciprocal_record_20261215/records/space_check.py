"""Checks of SPACE.md, the exact parts. Half a minute. Needs nothing but a compiler."""
import os,subprocess,tempfile,random
from collections import Counter,defaultdict
from itertools import combinations as C
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
HERE=os.path.dirname(os.path.abspath(__file__));T=tempfile.mkdtemp();subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{T}/held',f'{HERE}/held.cpp'],check=True)

# 1. Copying in a space that is itself rewritten: all spaces of at most 7 sites, every site blank or holding
st=[];W=[];K=[]
for l in subprocess.run([f'{T}/held','7','0'],capture_output=True,text=True,check=True).stdout.splitlines():
    x=l.split()
    if x[0]=='s':st.append(tuple(map(int,x[2:6]))+(tuple(map(int,x[6:])),))# sites, cells, how many hold, symmetries
    else:[(W if x[2]=='w' else K).append((int(x[1]),int(j),int(w))) for w,j in zip(x[3::2],x[4::2])]
n=len(st);M=np.zeros((n,n));[M.__setitem__((i,j),M[i,j]+w) for i,j,w in W+K]
a=np.array([s[3] for s in st],float);F=M/a[:,None];assert np.allclose(F,F.T)# from a to b as often as back, when every state counts once
assert all((st[i][2]>0)==(st[j][2]>0) for i,j,_ in W+K);print(n,'states: something held is never lost, although sites are sealed and written, and every step can be undone')
seen={next(i for i in range(n) if st[i][2]==1)};todo=list(seen)
while todo:
    for j in np.flatnonzero(M[todo.pop()]):
        if j not in seen:seen.add(j);todo.append(j)
assert len(seen)==sum(s[2]>0 for s in st)
by=defaultdict(float);alone={}
for i,s in enumerate(st):
    if s[2]:by[s[0],s[1],s[4] if 0 else tuple(sorted(s[4]))]+=1/a[i]
    else:alone[s[0],s[1],tuple(sorted(s[4]))]=alone.get((s[0],s[1],tuple(sorted(s[4]))),0)+1/a[i]
assert all(abs(by[k]/alone[k]-(2**k[0]-1))<1e-9 for k in by);print('with all steps equally likely a space counts 2^V - 1 times: once for each way to hold. That is a number of sites and says nothing about shape')

# 2. Other things that could be held, on spaces with equal counts. Ways to hold, as logarithms to base two, or as plain numbers
def rank2(R):
    R=[int(''.join(map(str,r)),2) for r in R];k=0
    while R:
        p=R.pop()
        if p:k+=1;b=p&-p;R=[r^p if r&b else r for r in R]
    return k
def colours(E,V,q):# ways to give each site one of q things so that neighbours differ
    N=[[b for a,b in E if a==v]+[a for a,b in E if b==v] for v in range(V)];c=[-1]*V
    def go(v):
        if v==V:return 1
        return sum((c.__setitem__(v,x),go(v+1),c.__setitem__(v,-1))[1] for x in range(q) if all(c[u]!=x for u in N[v]))
    return go(0)
import sys;sys.path.insert(0,f'{HERE}/../shortcuts');import count
rows=defaultdict(set)
for s in count.shapes(7):
    V=max(map(max,s))+1;E=sorted({e for c in s for e in C(sorted(c),2)});I={e:i for i,e in enumerate(E)};tri=sorted({t for c in s for t in C(sorted(c),3)});L=np.zeros((V,V));[L.__setitem__(e,1) or L.__setitem__(e[::-1],1) for e in E]
    loops=len(E)-rank2([[int(v in e) for e in E] for v in range(V)]);flat=len(E)-rank2([[int(e in set(C(t,2))) for e in E] for t in tri]);assert loops==len(s)+1 and flat==V-1
    rows[V,len(s)].add((loops,flat,colours(E,V,5),round(np.linalg.det((np.diag(L.sum(1))-L)[1:,1:]))))
print('sites, cells: (loops of links, links even on every triangle, neighbours that differ with 5 things, spanning trees)');[print('  ',k,sorted(v)) for k,v in sorted(rows.items())];assert len(rows[7,12])==2

# 3. In quantum theory the push of copying is an energy. On spaces with equal counts, against how even they are
def walk(V0,S0,seed,k):
    rnd=random.Random(seed);c=[frozenset(x) for x in C(range(5),4)];out=[]
    for i in range(60000):
        x=rnd.choice(c);q=rnd.randint(1,4);V=len({v for y in c for v in y})
        if q==1:
            if V>V0:continue
            v=min(set(range(V0+3))-{v for y in c for v in y});A=[x];B=[frozenset(t)|{v} for t in C(x,3)]
        else:
            t=frozenset(rnd.sample(sorted(x),5-q));A=[y for y in c if t<=y];u=frozenset().union(*A)-t
            if len(A)!=q or len(u)!=q or any(u<=y for y in c):continue
            B=[u|(t-{y}) for y in t]
        N=len(c)-len(A)+len(B)
        if abs(N-S0)>max(4,abs(len(c)-S0)):continue
        c=[y for y in c if y not in A]+B
        if i%60==0 and len(c)==S0 and len({v for y in c for v in y})==V0:out.append(list(c))
        if len(out)==k:break
    return out
def energy(s):
    v={x:i for i,x in enumerate(sorted({x for c in s for x in c}))};n=len(v);E=sorted({tuple(sorted((v[a],v[b]))) for c in s for a,b in C(c,2)});N=1<<n;b=np.arange(N);H=csr_matrix((N,N))
    for i in range(n):
        w=np.zeros(N)
        for a,c in E:
            if i in(a,c):w+=(b>>(c if i==a else a))&1
        H=H+csr_matrix((-w,(b,b^(1<<i))),(N,N))
    d=Counter(x for l in E for x in l);return float(eigsh(H,k=1,which='SA',return_eigenvectors=False)[0]),len(E),sum(1/(d[a]+d[c]) for a,c in E)
R=[]
for V,S,seed in((9,20,1),(10,24,2),(11,30,3)):R+=[energy(s) for s in walk(V,S,seed,25)]
R=np.array(R);A=np.c_[R[:,1],R[:,2]];f,*_=np.linalg.lstsq(A,R[:,0],rcond=None);print('energy of copying = %.4f x links %+.4f x (sum over links of one over the neighbours at both ends), to within %.4f of %.0f'%(*f,abs(A@f-R[:,0]).max(),abs(R[:,0]).max()),'| a site by itself would give',round(-4*(3/4)**1.5*.5,4),'for each link')
