"""One step outside the order: 16 parts. How do the islands of eight lie around the 1?   python edge.py"""
import io,contextlib,json
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    from islands import table
r=np.random.default_rng(4);out={};S=table(16);k=np.arange(16)[:,None]^np.arange(16)[None]
def mul(x,y):return np.bincount(k.ravel(),(S*np.outer(x,y)).ravel(),16)
rk=lambda A:int(np.linalg.matrix_rank(np.array(A),tol=1e-9))
def island(t):                                                 # 1, and each of the seven turned by the angle t toward its partner outside
    B=np.zeros((8,16));B[0,0]=1
    for i in range(1,8):B[i,i]=np.cos(t);B[i,8+i]=np.sin(t)
    return B
def closed(B):P=B.T@B;return max(np.linalg.norm((np.eye(16)-P)@mul(a,b)) for a in B for b in B)
print('turned by  0..180 degrees, closed at:',[d for d in range(0,180) if closed(island(np.radians(d)))<1e-9]);out['closed_at']=[d for d in range(0,180) if closed(island(np.radians(d)))<1e-9]
T=[island(np.radians(d)) for d in(0,60,120)]
fit=max(abs(np.linalg.norm(mul(a@B,b@B))-np.linalg.norm(a)*np.linalg.norm(b)) for B in T for a,b in r.normal(size=(200,2,8)));print('in all three do sizes fit: off by %.0e'%fit)
# the turn that carries one into the next: is it a symmetry of all 16?
def turn(sgn):
    c,s=-.5,sgn*3**.5/2;M=np.eye(16)
    for i in range(1,8):M[np.ix_([i,8+i],[i,8+i])]=[[c,-s],[s,c]]
    return M
for g in(1,-1):M=turn(g);print('turn by a third (%+d) is a symmetry of the whole: %.0e'%(g,max(np.linalg.norm(M@mul(a,b)-mul(M@a,M@b)) for a,b in r.normal(size=(50,2,16)))))
print('what any two of them share: %s parts;  all three together span %d of 16 (three separate ones would need %d);  overlap of partners %.2f'%([16-rk(np.r_[A,B]) for A,B in((T[0],T[1]),(T[0],T[2]),(T[1],T[2]))],rk(np.vstack(T)),1+3*7,T[0][1]@T[1][1]));out['span']=rk(np.vstack(T))
# symmetries that go smoothly: d(xy)=d(x)y+x d(y)
def der(n):
    S=table(n);C=np.zeros((n,n,n));I,J=np.meshgrid(range(n),range(n),indexing='ij');C[I,J,I^J]=S;R=np.zeros((n**3,n*n))
    for i in range(n):
        for j in range(n):
            for m in range(n):
                q=(i*n+j)*n+m
                for a in range(n):R[q,m*n+a]+=C[i,j,a];R[q,a*n+i]-=C[a,j,m];R[q,a*n+j]-=C[i,a,m]
    w,v=np.linalg.eigh(R.T@R);return v[:,w<1e-9].T.reshape(-1,n,n)
for n in(8,16):D=der(n);print('smooth symmetries of %d parts: %d'%(n,len(D)));out['der%d'%n]=len(D)
M=turn(1);print('the turn leaves them all alone (each of the three has the same color): %.0e'%max(abs(M@d-d@M).max() for d in D))
# as changes, and not as things: products of 'multiply from the left by something in island i'
L=lambda x:np.array([mul(x,e) for e in np.eye(16)]).T
def alg(B):
    G=[L(b) for b in B[1:]];A=[np.eye(16)];n=0
    while len(A)!=n:
        n=len(A);C=np.array([m.ravel() for m in A+[g@m for g in G for m in A]]);u,s,v=np.linalg.svd(C,full_matrices=False);A=[x.reshape(16,16) for x in v[s>1e-8*s[0]]]
    return np.array([m.ravel() for m in A])
A=[alg(B) for B in T];print('changes made from each: %s; from two together: %d; from all three together: %d of 256'%([len(a) for a in A],rk(np.r_[A[0],A[1]]),rk(np.vstack(A))));out['changes']=[[len(a) for a in A],rk(np.r_[A[0],A[1]]),rk(np.vstack(A))]
json.dump(out,open('edge.json','w'),indent=1)
