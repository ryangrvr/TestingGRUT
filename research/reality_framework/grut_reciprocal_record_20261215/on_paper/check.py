"""Small exact checks of PRICE.md and EQUATION.md. No world is grown and nothing is scored. Runs in a few seconds."""
import os,sys,random
from itertools import combinations as C
from collections import Counter
from math import log
import numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','shortcuts'))
import count
pieces=lambda c:{frozenset(s) for k in range(1,len(c)) for s in C(sorted(c),k)}

# PRICE 1. What each cell writes, and the count for a past. Random orders of writing, each piece followed by hand. D = 4: cells of five sites. D = 3: cells of four.
def past(D,writings,seed):
    rnd=random.Random(seed);first=frozenset(range(D+1));space={first-{v} for v in first};new=D+1;written=len(pieces(first));cells=1;sealed=0
    for _ in range(writings):
        order=sorted(space,key=sorted)
        while True:
            c=rnd.choice(order);k=rnd.randint(1,D)          # read k walls that share a face, write the other D+1-k
            if k==1:cell=c|{new};read=[c];break
            face=frozenset(rnd.sample(sorted(c),D+1-k));read=[w for w in space if face<=w];cell=frozenset().union(*read)
            if len(read)==k and len(cell)==D+1:
                opposite=cell-face
                if not any(opposite<=w for w in space):break
        new+=k==1;had=set().union(*map(pieces,read))|set(read);fresh=pieces(cell)-had
        open_=set().union(*map(pieces,space))|space;assert not fresh&open_      # nothing is written that is open at that moment
        assert len(fresh)==2**(D+1-k)-1
        sites=set().union(*space);space=space-set(read)|{w for w in (cell-{v} for v in cell) if w not in read};sealed+=len(sites)+(k==1)-len(set().union(*space));written+=len(fresh);cells+=1
    return written,cells,sealed,len(set().union(*space)),len(space)
for s in range(20):
    P,c,q,m,n=past(4,80,s);assert P==5*c+6*q+4*m+2*n-5
    P,c,q,m,n=past(3,80,s);assert P==3*c+2*q+4*m-5
print('pasts: pieces = 5 cells + 6 sealed sites + (4 sites + 2 cells of space - 5) with five-site cells, and 3 cells + 2 sealed sites + (4 sites of space - 5) with four-site cells, in 20 of 20 random pasts of each')

# PRICE 2. The count for closed worlds, on worlds made by moves that know nothing of writing
def world(D,n,seed):
    rnd=random.Random(seed);W={frozenset(x) for x in C(range(D+2),D+1)};new=D+2
    for _ in range(n):
        c=rnd.choice(sorted(W,key=sorted));k=rnd.randint(0,D)
        if k==0:W=W-{c}|{c-{v}|{new} for v in c};new+=1;continue
        face=frozenset(rnd.sample(sorted(c),D+1-k));star=[x for x in W if face<=x];ring=frozenset().union(*star)-face
        if len(star)==len(ring)==k+1 and not any(ring<=x for x in W):W=W-set(star)|{(ring|face)-{v} for v in face}
    return W
for D,want in((4,lambda s,c:6*s+5*c-10),(3,lambda s,c:2*s+3*c)):
    for s in range(20):
        W=world(D,150,s);P=set().union(*map(pieces,W));assert len(P)==want(sum(len(p)==1 for p in P),len(W))
print('closed worlds: 6 sites + 5 cells - 10 (five-site cells) and 2 sites + 3 cells (four-site cells), in 20 of 20 random worlds of each')
print('price a = 6 ln w, or 2 ln w with four-site cells:',{n:(round(6*log(w),3),round(2*log(w),3)) for n,w in(('w=1',1),('w=2',2),('w=3',3),('w=1/2',.5),('w=1/3',1/3),('w=2/3',2/3))})

# EQUATION 1 to 3, on every closed space of at most 7 sites
most=7;sym=count.shapes(most);K=list(sym);I={a:i for i,a in enumerate(K)};N=len(K)
ways=np.zeros((N,N));size=np.array([len(a) for a in K],float);sites=np.array([len({x for c in a for x in c}) for a in K],float);same=np.array([sym[a] for a in K],float)
for a in K:
    for b,n in Counter(count.tidy(b)[0] for b in count.moves([set(c) for c in a],most)).items():ways[I[a],I[b]]=n
assert np.array_equal(ways*same[None,:],(ways*same[None,:]).T)                  # ways from a to b, times the symmetries of b, is the same both ways round
M=ways.T*np.sqrt(same[:,None]/same[None,:]);assert np.allclose(M,M.T)
o=int(np.argmin(size));top=np.max(np.linalg.eigvalsh(M/np.sqrt(np.outer(size,size))));assert top<=6;g=.9/top
H=np.diag(size)-g*M;psi=np.linalg.inv(H)[:,o];v=np.zeros(N);v[o]=1/size[o];tot=v.copy()
for _ in range(5000):v=g*(M@v)/size;tot+=v
assert np.allclose(tot,psi,rtol=1e-9) and np.all(psi>0)
def Z(u):return np.linalg.inv(H+np.diag(u))[o,o]
e=1e-5;spent=np.array([(Z(-e*np.eye(N)[i])-Z(e*np.eye(N)[i]))/(2*e) for i in range(N)]);assert np.allclose(spent,psi**2,rtol=1e-6)
print(N,'kinds of space: the rule reads the same both ways, the sum over all pasts solves the equation, and the time spent in a space is the square of that sum')
# with a weight w for every piece written: the same equation with g w^5, a price of sites w^6, and a factor that depends only on the space at hand
w=.5;up=np.zeros((N,N));full=np.zeros((N,N))
for i in range(N):
    for j in range(N):
        if M[j,i]:
            k={3:1,1:2,-1:3,-3:4}[int(size[j]-size[i])];up[j,i]=M[j,i]*w**(2**(5-k)-1);full[j,i]=M[j,i]*w**5*(w**3 if k in(1,4) else 1)
phi=w**(sites+2*size);a=np.linalg.inv(np.diag(size)-g*up)[:,o];b=np.linalg.inv(np.diag(size)-g*full)[:,o];assert np.allclose(a/b,phi/phi[o]);assert np.allclose(full,full.T)
print('a weight for every piece written keeps the equation symmetric: it is a price of sites and a factor of the space at hand')

# EQUATION 4. The clash. One space, two pasts
def border(P):
    n=Counter(c-{v} for c in P for v in c);return {x for x,k in n.items() if k==1}
A=[frozenset(x) for x in((1,2,3,4,5),(1,2,3,4,6))];B=[frozenset(set(x)|{5,6}) for x in C((1,2,3,4),3)];assert border(A)==border(B)
def writes(P):# each past written in the order given: every piece by exactly one cell
    out=[];space=set()
    for i,c in enumerate(P):
        read=[c-{v} for v in c if c-{v} in space];assert i==0 or read
        had=set().union(*map(pieces,read),read) if read else set();new=pieces(c)-had;assert not new&set(out);out+=list(new);space=border(P[:i+1])
    return set(out)
S=border(A);skin=S|set().union(*map(pieces,S));inside=[writes(P)-skin for P in(A,B)]
fits=[[int(not(x&y)) for y in inside] for x in inside];print('one space of',len(S),'cells and 6 sites. Which half fits which mirror image, written once for ever:',fits,'determinant',round(np.linalg.det(fits)));assert fits==[[0,1],[1,0]]
