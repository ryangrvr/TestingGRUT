"""Exact spin matrices in the Jx basis, with a checked truncation for large occupation."""
from setup_chart import *
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh
from concurrent.futures import ProcessPoolExecutor
norm=np.linalg.norm
T=30/np.sqrt(486.)
mu=3/486
def eigen(H,num):
    n=H.shape[0]
    if n<=max(80,num+1):
        a,q=eigh(H.toarray())
        return a[:num],q[:,:num]
    v=np.random.default_rng(214).normal(size=n)
    return eigsh(H,k=num,sigma=-.5,which='LM',v0=v,tol=2.e-13)
def pair(N,L,cut):
    # u=J+/s. X and Y are sqrt(N) times the real and imaginary parts of u-1.
    # P is sqrt(N) Jz/N. Square before compressing to avoid a false soft edge.
    d=min(N+1,cut);u=np.arange(d,dtype=float)
    c=np.sqrt((u+1)*(1-u/N))
    R=sp.diags(c,1,shape=(d+1,d+1),format='csr')
    Y=R+R.T;P=(R-R.T)*.5
    X=sp.diags(-2*u/np.sqrt(N),format='csr')
    D=X@X+(Y@Y)[:d,:d];Y=Y[:d,:d]
    PP=-(P@P)[:d,:d];K=PP/(2*mu)
    if L==2:
        F=lambda x,y:sp.kron(x,y,format='csr')
        I=sp.eye(d,format='csr')
        B=3*(F(D,I)+F(I,D)-F(X,X)-F(Y,Y));K=F(K,I)+F(I,K)
        Y0=F(Y,I);Y1=F(I,Y)
        parity=np.add.outer(u,u).ravel()%2
    else:
        B=3*D;Y0=Y1=Y;parity=u%2
    e,o=np.flatnonzero(parity==0),np.flatnonzero(parity==1)
    K=K.tocsr();B=B.tocsr()
    # sigma selects the lowest states of a nonnegative matrix in each parity sector.
    output=[]
    for w in [.125,1.]:
        A=K+w*B;H=A[e][:,e];odd=A[o][:,o]
        E,g=eigen(H,1);g=g[:,0]
        a,Q=eigen(odd,18)
        assert a[0]>E[0]
        g0=Y0[o][:,e]@g;g1=Y1[o][:,e]@g
        q0=g0@Q;q1=g1@Q
        omitted=2*norm(g0-Q@q0)*norm(g1-Q@q1)
        gap=a-E[0]
        t=np.arange(1,257)*T/256
        value=2*(q0*q1)@np.sin(np.outer(gap,t))
        lam,U=eigh(2*np.eye(L)-np.eye(L,k=1)-np.eye(L,k=-1))
        freq=np.sqrt(3*w*lam/mu)
        exact=(U[0]*U[-1]/(mu*freq))@np.sin(np.outer(freq,t))
        bg=B[e][:,e]@g/N
        mean=g@bg
        output.append(dict(w=w,dim=d,ground=E[0]/N,mean_B=mean,
               B_rms=norm(bg),first=gap[0],fundamental=freq[0],err=norm(value-exact)/norm(exact),
               tail=omitted*16/norm(exact),residual=norm(H@g-E[0]*g),edge_weight=sum(g[
               (np.maximum(e//d,e%d) if L==2 else e)>=d-2]**2) if d<N+1 else 0.))
    return dict(N=N,stages=L,cut=cut,rows=output,ground_cost=output[1]['ground']-output[0]['ground'])
def one(t):
    r=pair(*t);print(*t,*[v['err'] for v in r['rows']],r['ground_cost'],flush=True);return r
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    jobs=[(2**n,L,112) for n in range(23) for L in (1,2)]
    jobs.extend((2**n,L,176) for n in (7,8,12,14,16,17,18,19,20,21,22) for L in (1,2))
    with ProcessPoolExecutor(2) as pool:
        dump(w/'doublet.json',list(pool.map(one,jobs)))
