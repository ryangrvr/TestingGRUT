"""Matter on the parts of space: one number on every place, contact, wall, piece and cell of a net in four dimensions. Its rule D uses only which part borders which (d) and lengths (M).
An idea of 27 December (WHAT_OTHERS_FOUND section 3) that passed its test on the 28th and was then left behind. For DROPPED_IDEAS.md.
Nets, ripples and strengths are those of the program, code in ../code."""
import sys,os,json,time,itertools as it,math
A_=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE+'/../code')
import numpy as np,scipy.sparse as sp,scipy.linalg as la
import stay_light as sl
sys.argv=A_
SUB=[list(it.combinations(range(5),p+1)) for p in range(5)]
class Parts:
    def __init__(o,X,box,cells=None):
        o.X=np.asarray(X,float);o.box=np.asarray(box,float)
        n=sl.Net(o.X,o.box) if cells is None else cells;o.net=n;o.V,o.Z=n.V,n.Z;T=len(o.V);o.T=T;o.S=[{} for _ in range(5)];o.idx=[];o.sg=[];o.base=[]
        for p in range(5):
            I=np.zeros((T,len(SUB[p])),int);G=I*0;B=I*0
            for c in range(T):
                for a,f in enumerate(SUB[p]):
                    m=[(int(o.V[c,i]),*map(int,o.Z[c,i])) for i in f];lo=min(q[0] for q in m);best=None
                    for L in [q for q in m if q[0]==lo]:# the name of a part does not depend on where it is seen from
                        r=[((q[0],*(np.array(q[1:])-L[1:]).tolist()),i) for q,i in zip(m,f)];r.sort(key=lambda t:(t[0][1:]!=(0,)*4 or t[0][0]!=lo,t[0]));k=tuple(t[0] for t in r)
                        if best is None or k<best[0]:best=(k,[t[1] for t in r])
                    I[c,a]=o.S[p].setdefault(best[0],len(o.S[p]));w=best[1];G[c,a]=round(np.linalg.det(np.eye(len(w))[[f.index(x) for x in w]]));B[c,a]=w[0]
            o.idx.append(I);o.sg.append(G);o.base.append(B)
        o.n=[len(s) for s in o.S];o.one=[np.isin(np.arange(I.size),np.unique(I.ravel(),return_index=True)[1]).reshape(I.shape) for I in o.idx];o.off=np.concatenate([[0],np.cumsum(o.n)])
        e={};o.edge=np.zeros((T,5,5),int);o.es=np.zeros((T,5,5))# contacts, seen from a cell: number and sense
        for a,(i,j) in enumerate(SUB[1]):o.edge[:,i,j]=o.edge[:,j,i]=o.idx[1][:,a];s=np.where(o.base[1][:,a]==i,1,-1);o.es[:,i,j]=s;o.es[:,j,i]=-s
        Q=o.X[o.V]+o.Z*o.box;o.Q=Q;o.vec=np.zeros((o.n[1],4))
        for a,(i,j) in enumerate(SUB[1]):s=o.es[:,i,j][:,None];o.vec[o.idx[1][:,a]]=(Q[:,j]-Q[:,i])*s
    def mass(o,Q=None,G=None):# how much a number on each part weighs, from lengths alone, cell by cell (Whitney)
        if G is None:e=(o.Q if Q is None else Q);e=e[:,1:]-e[:,:1];G=e@e.transpose(0,2,1)
        vol=np.sqrt(np.linalg.det(G))/24;g=np.linalg.inv(G);L=np.zeros((o.T,5,5));L[:,1:,1:]=g;L[:,0,1:]=L[:,1:,0]=-g.sum(1);L[:,0,0]=g.sum((1,2));o.vol=vol;R=[]
        two=(np.ones((5,5))+np.eye(5))/30
        for p in range(5):
            F=SUB[p];M=np.zeros((o.T,len(F),len(F)))
            for a,f in enumerate(F):
                for b,h in enumerate(F):
                    for i in range(p+1):
                        for j in range(p+1):
                            r=[x for k,x in enumerate(f) if k!=i];s=[x for k,x in enumerate(h) if k!=j];dd=np.linalg.det(L[:,r][:,:,s]) if p else 1.
                            M[:,a,b]+=(-1)**(i+j)*two[f[i],h[j]]*dd
            R.append(M*vol[:,None,None]*math.factorial(p)**2*(o.sg[p][:,:,None]*o.sg[p][:,None]))
        return R
    def rule(o,M,q=None,th=None):# the rule for a wave q in a field th on the contacts. Returned: numbers on the even parts to numbers on the odd ones
        ph=np.zeros(o.n[1]) if th is None else np.array(th,float)
        if q is not None:ph=ph+o.vec@np.asarray(q,float)
        go=lambda i,j:np.exp(1j*ph[o.edge[np.arange(o.T),i,j]]*o.es[np.arange(o.T),i,j]) if np.ndim(i) or i!=j else np.ones(o.T)# carried from corner j to corner i of the same cell
        W=np.ones((o.T,5,5),complex)
        for i in range(5):
            for j in range(5):
                if i!=j:W[:,i,j]=np.exp(1j*ph[o.edge[:,i,j]]*o.es[:,i,j])
        r=np.arange(o.T);N=o.off[-1];MM=np.zeros((N,N),complex);d=np.zeros((N,N),complex)
        for p in range(5):
            b=o.base[p];u=W[r[:,None],0,b];K=M[p]*u.conj()[:,:,None]*u[:,None];I=o.off[p]+o.idx[p];np.add.at(MM,(I[:,:,None],I[:,None]),K)
            if p<4:
                for a,f in enumerate(SUB[p+1]):
                    row=o.off[p+1]+o.idx[p+1][:,a]
                    u1=o.one[p+1][:,a]# each part once. A place may touch its own copy, and then two borders fall together and are added
                    for k in range(p+2):h=tuple(x for x in f if x!=f[k]);j=SUB[p].index(h);col=o.off[p]+o.idx[p][:,j];np.add.at(d,(row[u1],col[u1]),((-1)**k*o.sg[p+1][:,a]*o.sg[p][:,j]*W[r,o.base[p+1][:,a],o.base[p][:,j]])[u1])
        o.d=d
        if th is None and q is None:assert abs(d@d).max()<1e-12,'the border of a border is not nothing'
        par=np.concatenate([np.full(x,p%2) for p,x in enumerate(o.n)]);C=la.cholesky(MM,lower=True);A=MM@d;D=A+A.conj().T;X=la.solve_triangular(C,D,lower=True);X=la.solve_triangular(C,X.conj().T,lower=True).conj().T;o.hand=float(abs(X[np.ix_(par==0,par==0)]).max());return X[np.ix_(par==1,par==0)]
def chance(N,seed):g=np.random.default_rng(seed);box=np.full(4,N**.25);return Parts(g.random((N,4))*box,box)
if __name__=='__main__' and A_[1:]==['check']:
    for nm,o in(('chance 12',chance(12,1)),('rows 16',Parts(sl.grid((2,2,2,2),(2.,)*4).X,(2.,)*4,sl.grid((2,2,2,2),(2.,)*4)))):
        M=o.mass();R=o.rule(M);k=np.array([.3,.1,-.2,.15]);s0=la.svdvals(R)[::-1];s=la.svdvals(o.rule(M,k))[::-1];one=np.ones(o.n[0]);v=[abs(sum(M[0][c].sum() for c in range(o.T))/o.box.prod()-1)]
        dx=o.vec;vol1=[sum(dx[o.idx[1][:,a],i]*M[1][:,a,b]*dx[o.idx[1][:,b],j] for a in range(10) for b in range(10)).sum() for i in range(4) for j in range(4)]
        g=np.random.default_rng(3);chi=g.normal(size=o.n[0]);
        print(nm,'parts',o.n,'even less odd',sum((-1)**p*x for p,x in enumerate(o.n)),'| border of a border %.0e'%abs(o.d@o.d).max() if False else '','| hands mix %.0e'%o.hand,'| a constant weighs as its space, places %.0e'%v[0],'contacts %.0e'%abs(np.array(vol1).reshape(4,4)/o.box.prod()-np.eye(4)).max(),'\n   light at rest: even parts',int((s0<1e-8).sum()),'odd as many | wave of %.4f: costs'%np.linalg.norm(k),np.round(s[:9],4))
