"""Galerkin matrices of each finite, even spin sector and fixed-coordinate propagators."""
from conversion_inputs import *
from scipy.sparse import csr_matrix,diags,kron,eye
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh
from itertools import product
sizes=[256,512,1024,2048,4096,8192]
def matrices(s,l,d,cut):
    N=2*s;mu=l/486
    # Same Jx basis as the parent. Square the operators before projecting.
    j=np.arange(cut);R=diags(np.sqrt((j+1)*(1-j/N)),1,shape=(cut+1,cut+1))
    Y=R+R.T;P=(R-R.T)*.5
    X=np.diag(-2*j/np.sqrt(N))
    D=X@X+(Y@Y).toarray()[:cut,:cut]
    F=-(P@P).toarray()[:cut,:cut]/(2*mu)
    U=eigh(F+np.sqrt(.125)*l*D,subset_by_index=(0,d-1))[1]
    # The local eigencoordinates have alternating parity.
    parity=(U[1::2]**2).sum(0)
    assert np.max(abs(parity-np.arange(d)%2))<1e-7
    def project(A):
        M=U.T@A@U
        M[np.abs(M)<1e-10]=0
        return csr_matrix(M)
    X,Y,D,F=map(project,[X,Y.toarray()[:cut,:cut],D,F])
    # Keep tensor states with even total excitation index smaller than d.
    # Construct in the local product basis, compress after each insertion.
    m=l-1
    ids=np.array([i for i,a in enumerate(product(range(d),repeat=m)) if sum(a)<d and sum(a)%2==0])
    def term(A,B=None):
        out=[]
        for i in range(m-(B is not None)):
            t=kron(eye(d**i),A,format='csr')
            if B is not None:t=kron(t,B,format='csr')
            t=kron(t,eye(d**(m-i-1-(B is not None))),format='csr')
            out.append(t[ids][:,ids])
        return sum(out)
    return term(F),l*(term(D)-term(X,X)-term(Y,Y))
def reduced(s,l,r,d,cut):
    K,B=matrices(s,l,d,cut)
    rng=np.random.default_rng(572)
    samples=[];ground=[]
    for W in np.geomspace(.125,1,7):
        h=K+W*B
        if len(h.data)<8000:
            a,Q=eigh(h.toarray(),subset_by_index=(0,5))
        else:
            a,Q=eigsh(h,k=6,sigma=0,which='LM',v0=rng.normal(size=h.shape[0]),tol=1e-11)
        samples.append(Q*np.array([1,.05,.015,.005,.002,.001]))
        ground.append(a[0])
    # Snapshot basis at the two limits and five interior fractions.
    V=np.linalg.svd(np.column_stack(samples),full_matrices=False)[0][:,:r]
    def proj(h):
        t=V.T@(h@V)
        return .5*(t+t.T)
    k,b=map(proj,[K,B])
    a,U=eigh(k+.125*b)
    k=U.T@k@U;b=U.T@b@U
    k=(k+k.T)/2;b=(b+b.T)/2
    err=[abs(eigh(k+x*b,eigvals_only=True)[0]-g) for x,g in zip(np.geomspace(.125,1,7),ground)]
    return k,b,dict(s=s,legs=l,N=2*s,r=r,dim=K.shape[0],cut=cut,d=d,
        ground=ground[0]/(2*s),cost=(ground[-1]-ground[0])/(2*s),initial_B=b[0,0]/(2*s),
        projected_cost=(eigh(k+b,eigvals_only=True)[0]-a[0])/(2*s),
        max_ground_difference=max(err)/(2*s),energy=a[0]/(2*s))
def table(k,b,step):
    # Exact average conjugation of B over a half kick at fixed position.
    t=.5/step;W=np.linspace(.125,1,1025)
    E,V=np.linalg.eigh(k[None,:,:]+W[:,None,None]*b)
    tr=V.swapaxes(1,2)
    u=(V*np.exp(-1j*t*E[:,None,:]))@tr
    phase=(E[:,:,None]-E[:,None,:])*(t/2)
    A=V@((tr@b@V)*np.sinc(phase/np.pi)*np.exp(1j*phase))@tr
    assert np.max(abs(u.conj().swapaxes(1,2)@u-np.eye(len(k))))<2e-13
    return np.stack((u,A),axis=1)
def make(job):
    w,s,r=job;rows=[]
    for l in [3,5]:
        d=(22 if l==3 else 12) if r==6 else (32 if l==3 else 16)
        k,b,row=reduced(s,l,r,d,144 if r==6 else 192)
        rows.append(row)
        for step in ([32,48,96] if r==6 else [64,128]):
            file=w/f'tab{s}_{r}_{step}_{l}'
            with open(file,'wb') as f:
                k.tofile(f);b.tofile(f);table(k,b,step).tofile(f)
        print(s,l,r,row['cost'],row['initial_B'],row['max_ground_difference'],flush=True)
    save(w/f'spin{s}_{r}.json',rows)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    for s in sizes:make((w,s,6))
    for s in [256,8192]:make((w,s,12))
