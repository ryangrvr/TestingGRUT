"""A message in the phase between two relationships. For GOING_ROUND.md. The construction is the reviewer's (issue 36); rebuilt here with letting_go.py, where the spins are only the five ways to be zero.
python phase.py     about a minute; writes phase.json"""
import sys,os,json,math
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['x','n'];import letting_go as l,numpy as np
from itertools import permutations,product
from collections import Counter
from scipy.sparse import block_diag,kron,eye
from scipy.sparse.linalg import expm_multiply
R={};H_=.05
def spin(g):return l.V.T@np.eye(20)[:,[l.X3.index(tuple(sorted(g[i] for i in t))) for t in l.X3]]@l.V
NAMES=[(list(a)+list(b),1) for a in permutations(range(3)) for b in permutations(range(3,6))];NAMES+=[([ (x+3)%6 for x in g],-1) for g,_ in NAMES]# all ways to name the six, also with every arrow turned
def rename(e,g,s):return tuple(sorted((g[i],g[j]) if s==1 else (g[j],g[i]) for i,j in e))
A=tuple(sorted(((2,1),(4,5),(0,4),(1,4),(1,5),(2,3),(5,2))));B=tuple(sorted(((2,1),(4,5),(0,3),(0,4),(5,0),(1,4),(1,5))))
pair=np.array([np.prod([int(i in x)-int(j in x) for i,j in((0,4),(1,2),(3,5))]) for x in l.X3],float);pair=l.V.T@pair;pair/=np.linalg.norm(pair)# three settled pairs
def even(e):# the same whoever is called what
    y=np.zeros((len(l.ALL),5))
    for g,s in NAMES:y[l.AT[rename(e,g,s)]]+=spin(g)@pair
    return (y/np.linalg.norm(y)).ravel()
def D(J=1.):
    o=[]
    for e in l.ALL:d=Counter(z for p in e for z in p);o.append(.75*len(e)*l.ONE+J*sum((l.SS[p] for p in e if d[p[0]]+d[p[1]]>2),np.zeros((5,5))))
    return block_diag(o,format='csr')
H=D()-H_*kron(l.MOVE,eye(5),format='csr');u,v=even(A),even(B);inside=lambda e:(sum(i<3 and j<3 for i,j in e),sum(i>=3 and j>=3 for i,j in e));Q=np.repeat([inside(e)!=(1,1) for e in l.ALL],5)
plus,minus=(u+1j*v)/2**.5,(u-1j*v)/2**.5;go=lambda x,t:expm_multiply(-1j*t*H,x);p=lambda x:float((abs(x[Q])**2).sum())
R['receiver at 18']=[p(go(plus,18.)),p(go(minus,18.))];R['same after turning all arrows']=[float(abs(u@v)),float(abs(u@u-1))]
c={t:(p(go(plus,t))-p(go(minus,t)))/t**3 for t in(.4,.2)};R['beginning of the signal, over t^3, at t to 0']=dict(measured=(4*c[.2]-c[.4])/3,formula=1.5*H_**2)
# does such a phase come about by itself? Start from the plain shape A alone, and see how much it is on its way to B
j=lambda x:float(2*np.imag(np.conj(u@x)*(v@x)));T=np.arange(0,201,2.);x=u.astype(complex);y=v.astype(complex);tr=[]
for t in T:tr.append((float(t),j(x),j(y)));x=go(x,2.);y=go(y,2.)
tr=np.array(tr);R['phase that comes about by itself']=dict(from_A_largest=float(tr[:,1].max()),from_A_least=float(tr[:,1].min()),from_B_largest=float(tr[:,2].max()),from_B_least=float(tr[:,2].min()),worst_difference_between_the_two=float(abs(tr[:,1]+tr[:,2]).max()))
# when does a going-round last? A real law on n shapes in an even ring, and the same with the ties a little uneven
rng=np.random.default_rng(1);ring={}
for n in(2,3,4,5,6):
    M=np.zeros((n,n))
    for i in range(n):M[i,(i+1)%n]-=1;M[(i+1)%n,i]-=1
    w=np.linalg.eigvalsh(M);same=int((np.diff(w)<1e-9).sum());ring[str(n)]=dict(pitches=w.round(4).tolist(),pairs_of_the_same_pitch=same)
R['even ring of n shapes']=ring;gap=[]
for d in(.1,.01,.001):
    g=[]
    for _ in range(2000):
        N=rng.normal(size=(3,3))*d;M=-(np.ones((3,3))-np.eye(3))+(N+N.T)/2;w=np.linalg.eigvalsh(M);g.append(w[2]-w[1])
    gap.append((d,float(np.median(g))))
R['ring of three, uneven by d: difference of the two pitches']=gap
if __name__=='__main__':json.dump(R,open(f'{HERE}/phase.json','w'),indent=1);print(json.dumps(R,indent=1))
