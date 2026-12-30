"""Three families: from three roles, or from three facts?   python three.py"""
import io,contextlib,json
from collections import Counter
from fractions import Fraction as Fr
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):import charges as c
M=c.M;out={};r=np.random.default_rng(0);cj=np.array([1.]+[-1]*7)
# ---- how many facts can exclude each other? n x n tables of numbers with d parts, X o Y = (XY+YX)/2 -------------------------------------
mm=lambda A,B:np.einsum('ija,jkb,abc->ikc',A,B,M,optimize=True);jo=lambda A,B:(mm(A,B)+mm(B,A))/2
def herm(n,d):A=np.zeros((n,n,8));A[...,:d]=r.normal(size=(n,n,d));return (A+np.swapaxes(A,0,1)*cj)/2
print('does asking again in another order give the same? largest difference, for tables of so many facts:')
for d in(1,2,4,8):
    row=[]
    for n in(2,3,4,5):
        w=0
        for _ in range(20):X,Y=herm(n,d),herm(n,d);X2=jo(X,X);w=max(w,abs(jo(X2,X2)-jo(X,jo(X,X2))).max(),abs(jo(jo(X2,Y),X)-jo(X2,jo(Y,X))).max())
        row.append(w<1e-9)
    print('   numbers with %d parts: %s'%(d,', '.join('%d facts %s'%(n,'yes' if k else 'NO') for n,k in zip((2,3,4,5),row))));out['parts %d'%d]=[bool(x) for x in row]
# ---- three facts and what is between them -----------------------------------------------------------------------------------------------------
def tab(v):X=np.zeros((3,3,8));X[0,0,0],X[1,1,0],X[2,2,0]=v[:3];ch,be,af=v[3:11],v[11:19],v[19:27];X[2,1]=ch;X[1,2]=cj*ch;X[1,0]=be;X[0,1]=cj*be;X[2,0]=af;X[0,2]=cj*af;return X
def vec(X):return np.concatenate([[X[0,0,0],X[1,1,0],X[2,2,0]],X[2,1],X[1,0],X[2,0]])
v=r.normal(size=27);X=tab(v);X2=jo(X,X);X3=jo(X,X2);tr=lambda A:A[0,0,0]+A[1,1,0]+A[2,2,0];det=(tr(X3)-1.5*tr(X)*tr(X2)+.5*tr(X)**3)/3
a1,a2,a3=v[:3];ch,be,af=v[3:11],v[11:19],v[19:27];print('volume of three facts = a b c - a|change|^2 - b|after|^2 - c|before|^2 + 2 <after, change x before>:',np.isclose(det,a1*a2*a3-a1*ch@ch-a2*af@af-a3*be@be+2*af@np.einsum('i,j,ijk',ch,be,M)))
C=np.array([[vec(jo(tab(e),tab(f))) for f in np.eye(27)] for e in np.eye(27)])
def null(R):w,u=np.linalg.eigh(R.T@R);return u[:,w<1e-8*max(1,w[-1])].T
def ders():
    A=[]
    for i in range(27):
        for j in range(i+1):
            q=np.zeros((27,729))
            for k in range(27):q[k,k*27:(k+1)*27]+=C[i,j]
            for m in range(27):q[:,m*27+i]-=C[m,j];q[:,m*27+j]-=C[i,m]
            A.append(q)
    return null(np.vstack(A)).reshape(-1,27,27)
G=ders();comb=lambda G,R:[sum(p*g for p,g in zip(v,G)) for v in null(R)];fix=lambda G,*i:comb(G,np.array([np.concatenate([g[:,k] for k in i]) for g in G]).T)
G1,G3=fix(G,0),fix(G,0,1,2);print('turns that keep all relations between facts: %d; that leave one fact alone: %d; that leave all three alone: %d'%(len(G),len(G1),len(G3)));out['turns']=[len(G),len(G1),len(G3)]
K=c.K;P=c.null(c.P)
def emb(t):g=np.zeros((27,27));[g.__setitem__((slice(3+8*k,11+8*k),)*2,t[k]) for k in range(3)];return g
rule=[emb([c.skew(p[k*K:(k+1)*K]) for k in range(3)]) for p in P];A=np.array([g.ravel() for g in G3]);print('these are just the ways of carrying the rule after = change x before:',np.linalg.matrix_rank(np.vstack([A,[g.ravel() for g in rule]]),tol=1e-7)==len(G3)==len(rule))
S=null(np.array([np.concatenate([g[k,1:3] for k in range(27)]) for g in G1]).T) if 0 else None
m=sum(g@g for g in G1);ev=np.round(np.linalg.eigvalsh(-m)/np.linalg.eigvalsh(-m)[-1],4);print('with one fact left alone the rest falls into pieces of',dict(Counter((ev+0.).tolist())))
# ---- road A ---------------------------------------------------------------------------------------------------------------------------------------------
ten=[emb(t) for t in c.g];op=lambda s:(lambda v:[sum(p*t[k] for p,t in zip(v,c.g)) for k in range(3)])(np.linalg.lstsq(c.W.T,s,rcond=None)[0]@c.ce);Qt=op(c.q);J=c.J;q=lambda k,i:float(-(J@Qt[k])[i,i]);nm=('change','before','after')
print('A. electric charges (single, triple):',{n:(str(Fr(q(k,0)).limit_denominator(9)),str(Fr(q(k,2)).limit_denominator(9))) for k,n in enumerate(nm)})
for k in range(3):a,b=[(k+1)%3,(k+2)%3];print('   if "%s" is what changes, the matter is %s and %s: singles %s, triples %s'%(nm[k],nm[a],nm[b],sorted(abs(round(q(j,0),3))+0. for j in(a,b)),sorted(round(q(j,2),3) for j in(a,b))))
B=[np.eye(24)[[i for j in range(3) if j!=k for i in range(8*j,8*j+8)]] for k in range(3)];print('   three times 16 would be 48; separate among them: %d'%np.linalg.matrix_rank(np.vstack(B)))
sg=np.zeros((27,27));CC=np.diag(cj)                               # going round: (1,2,3)->(2,3,1) of the three facts
Pm=np.zeros((27,27))
for i,e in enumerate(np.eye(27)):Y=tab(e);Pm[:,i]=vec(Y[np.ix_([1,2,0],[1,2,0])])
print('   going round is a symmetry of the whole: %.0e'%max(abs(Pm@vec(jo(tab(x),tab(y)))-vec(jo(tab(Pm@x),tab(Pm@y)))).max() for x,y in r.normal(size=(20,2,27))))
same=comb(G3,np.array([(g@Pm-Pm@g).ravel() for g in G3]).T);st=comb(ten,np.array([(g@Pm-Pm@g).ravel() for g in ten]).T);print('   what is the same for all three roles: %d, with the sign %d (color)'%(len(same),len(st)));out['A']=[len(same),len(st)]
# ---- road B ---------------------------------------------------------------------------------------------------------------------------------------------
col=[a@b-b@a for a in ten for b in ten];Q=emb(Qt);b_=emb(op(c.b));ck=lambda V,L:[x for x in V if all(abs(g@x).max()<1e-8 for g in L)]
F=null(np.vstack(col));F1=null(np.vstack(col+[Q]));F2=null(np.vstack(col+[Q,b_]));print('B. facts and relations without color: %d; also without electric charge: %d; also without the other charge: %d'%(len(F),len(F1),len(F2)))
R=np.array([np.concatenate([(g@k-k@g).ravel() for k in col[:40]]) for g in G]).T;T=comb(G,R);T0=comb(T,np.array([(g@Q-Q@g).ravel() for g in T]).T);print('   turns of the facts into each other that leave color alone: %d; that also leave the electric charge alone: %d'%(len(T),len(T0)))
def mixes(g,i,j):e=np.zeros(27);e[i]=1;x=g@e;return np.linalg.norm(x)>1e-7,x
pairs={(0,1):'first and second (before)',(1,2):'second and third (change)',(0,2):'first and third (after)'};sl={(0,1):slice(11,19),(1,2):slice(3,11),(0,2):slice(19,27)}
for p,n in pairs.items():print('   facts %s can mix without changing the charge: %s'%(n,any(np.linalg.norm(g[sl[p],p[0]])>1e-7 for g in T0)))
out['B']=[len(F),len(F1),len(F2),len(T),len(T0)];json.dump(out,open('three.json','w'),indent=1)
