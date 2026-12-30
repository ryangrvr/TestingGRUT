"""The state of least disagreement, with a comparison that never asks for a body in four dimensions. The rule is the reviewer's. Each piece knows, from the products of its arrows alone, how the squared edges of each of its walls share out among the three. For NO_BODY_GIVEN.md.
python no_body_given.py check    what has to hold exactly, and other starts"""
import sys,os,json,math,time,itertools as it
argv=list(sys.argv);HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['x','n']
import numpy as np,the_turn as tt
from the_turn import Five
from scipy.sparse.linalg import LinearOperator,eigsh
def shares(j,X13,X12):# for a piece with walls of j halves: for each wall b and each other wall c the share R of the edge they have in common, among the three squared edges of wall b
    C=[x/2*(x/2+1) for x in j];n=len(X13);I=np.eye(n);X={(0,2):X13,(0,1):X12};X[0,3]=-C[0]*I-X12-X13;X[2,3]=((C[0]+C[1]-C[2]-C[3])*I+2*X12)/2;X[1,3]=((C[0]+C[2]-C[1]-C[3])*I+2*X13)/2;X[1,2]=((C[0]+C[3]-C[1]-C[2])*I+2*X[0,3])/2;Q={}
    for (b,c),x in X.items():Q[b,c]=Q[c,b]=C[b]*C[c]*I-x@x-x
    R={}
    for b in range(4):
        w,v=np.linalg.eigh(sum(Q[b,c] for c in range(4) if c!=b));assert w.min()>0;h=(v*w**-.5)@v.T
        for c in range(4):
            if c!=b:R[b,c]=h@Q[b,c]@h
    return R,Q,X
class Local(Five):
    def bilinear(s):
        s.R=[];s.Q=[];s.XX=[]
        for a in range(5):r,q,x=shares(s.w[a],*s.X[a]);s.R.append(r);s.Q.append(q);s.XX.append(x)
        s.S=[0*np.eye(n) for n in s.n];s.T=[]
        for a,b in it.combinations(range(5),2):
            A=[];B=[]
            for c in range(5):
                if c not in(a,b):A.append(s.R[a][(b-a)%5-1,(c-a)%5-1]);B.append(s.R[b][(a-b)%5-1,(c-b)%5-1])
            s.S[a]=s.S[a]+sum(m@m for m in A)/30;s.S[b]=s.S[b]+sum(m@m for m in B)/30;s.T.append((a,b,np.array(A),np.array(B)))
    def act(s,y):
        y=y.reshape(s.n);on=lambda M,k,y:np.moveaxis(np.tensordot(M,y,(1,k)),0,k);z=sum(on(s.S[k],k,y) for k in range(5))
        for a,b,A,B in s.T:
            for m,k in zip(A,B):z=z-on(m,a,on(k,b,y))/15
        return z
    def lowest(s,k=6,start=None,tol=1e-8):
        N=int(np.prod(s.n));f=lambda y:s.act(y).ravel()
        if N<900:w,v=np.linalg.eigh(np.array([f(e) for e in np.eye(N)]));return w[:k],v[:,:k]
        w,v=eigsh(LinearOperator((N,N),matvec=f,dtype=float),k=k,which='SA',tol=tol,v0=start);i=np.argsort(w);return w[i],v[:,i]
if __name__=='__main__' and argv[1]=='check':
    s=Local(1,1);P=lambda x:.25*np.eye(2)-x;print('one half: R = 1/6 + P/3 to %.0e'%max(abs(s.R[0][b,c]-np.eye(2)/6-P(s.XX[0][min(b,c),max(b,c)])/3).max() for b in range(4) for c in range(4) if b!=c),'| glued state disagrees by %.8f, a ninth of 5/14 is %.8f'%(float(np.vdot(s.glued(),s.act(s.glued()))),5/14/9))
    for J,K in((3,3),(4,6),(7,9),(10,16)):
        s=Local(J,K);bad=max(abs(sum(s.R[a][b,c] for c in range(4) if c!=b)-np.eye(s.n[a])).max() for a in range(5) for b in range(4));lo=min(np.linalg.eigvalsh(r).min() for R in s.R for r in R.values());p=max(abs(s.XX[a][0,1]@s.XX[a][0,2]-s.XX[a][0,2]@s.XX[a][0,1]).max() for a in range(5));print(J,K,'shares add up to one within %.0e, least share %.3f'%(bad,lo),'states',np.prod(s.n))
        g=s.glued().ravel();w,v=s.lowest(8,np.random.default_rng(1).normal(size=len(g)));print('   lowest of all states',np.round(w,6),'part of the glued state in them',np.round(abs(g@v)*s.norm/ s.norm,5));r=s.least();print('   lowest that the glued state can see %.6f'%r['least'],'its part',round(math.sqrt(r['share']),5))
