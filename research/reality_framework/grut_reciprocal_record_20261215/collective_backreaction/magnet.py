"""An explicit gauge readout on physically distinct bypass legs. Test encoding separately from dynamics."""
from chart_inputs import *
from circulation import evolve
import scipy.sparse as sp
from network import grad
from scipy.sparse.csgraph import connected_components
ld=np.longdouble

def nullspace(w,i):
    # Equal-length private lines, all w=1/8. In each Dirichlet mode the endpoint
    # cancellation matrix is an oriented or signless incidence on a bipartite subgraph.
    chart=w/f'chart{i}'
    n,b,e,M=map(int,(chart/'size').read_text().split())
    l=np.fromfile(chart/'length',dtype=np.int32)
    edges=np.fromfile(chart/'edges',dtype=np.int32).reshape(-1,3)[b:]
    pos=np.fromfile(chart/'points',dtype=np.int32).reshape(-1,3)
    data=[]
    for h in np.unique(l):
        a,c,_=edges[l==h].T
        assert np.all((pos[a].sum(axis=1)-pos[c].sum(axis=1))%2)
        adj=sp.csr_matrix((np.ones(len(a)),(a,c)),shape=(n,n))
        components=connected_components(adj,directed=False,return_labels=False)
        rank=len(a)-n+components
        data.append(dict(length=int(h),lines=len(a),cycles=rank,modes=int(h-1)*rank))
    return dict(index=i,groups=data,stages=M,modes=sum(q['modes'] for q in data))

def check(v,w,i):
    g,b,z=graph(v,i);m=g.e-b;assert g.f==g.C.shape[0]
    raw=[r[0] for r in paths(g,b)]
    l=np.array(list(map(len,raw)));idx=np.concatenate(raw)
    owner=np.repeat(np.arange(m),l)
    P=sp.csr_matrix((np.sign(idx).astype(ld),(abs(idx)-1,owner)),shape=(b,m))
    C=g.C.astype(ld);G=g.G.astype(ld)
    assert (G[:b].T@P-G[b:].T).nnz==0
    offset=np.cumsum(l)-l;left=np.arange(len(owner))+g.n-owner-1
    right=left+1;left[offset]=g.i[b:];right[offset+l-1]=g.j[b:]
    N=g.n+sum(l-1);H=grad(left,right,N).astype(ld)
    edges=sp.vstack((sp.hstack([G,sp.csr_matrix((g.e,N-g.n),dtype=ld)]),H)).tocsr()
    assert edges.shape==(g.e+sum(l),N)
    assert np.all(right[np.setdiff1d(np.arange(len(owner)),offset+l-1)]==np.arange(g.n,N))
    field,Z,times=evolve(g)
    psi=np.zeros(g.n,dtype=ld);psi[0]=ld(1)/32
    chargefield=G@psi;rho=np.r_[G.T@chargefield,np.zeros(N-g.n,dtype=ld)]
    Dinit=chargefield+C.T@field.astype(ld)
    Ainit=C.T@(.005*np.sin(.137*np.arange(g.f))).astype(ld)
    x=np.fromfile(w/f'smooth{i}_256.x').reshape(17,m)
    assert min(x[12])==1 and min(x[0])==1
    norm=lambda a:np.sqrt(a@a)
    ma=lambda a:float(max(abs(a)))
    def attempt(j,A,D,orig):
        # Spare pair initially empty. The external Maxwell comparison is independent
        # of the neutral packet that sets the mechanical path.
        theta=(1-x[j].astype(ld))*np.arccos(ld(0))
        c=np.cos(theta);s=np.sin(theta)
        h=P.T@A[:b];L=A[b:]-h
        direct=h+c*L
        legs=np.sign(idx)*A[abs(idx)-1]+(s*L/l)[owner]
        AH=np.add.reduceat(legs,offset)
        Dr=D[:b]+P@((1-c-s)*D[b:])
        Dlive=np.r_[Dr,c*D[b:],(s*D[b:])[owner]]
        naive=np.r_[D[:b],c*D[b:],(s*D[b:])[owner]]
        observable=np.r_[A[:b],h+c*(direct-h)+s*(AH-h)]
        curl=C@A
        def diff(a):return float(norm(a)/max(norm(curl),ld('1e-30')))
        only=C@np.r_[A[:b],direct];rec=C@observable
        selected=C@np.r_[A[:b],np.where(x[j]>=.5,direct,AH)]
        return dict(sample=j,active=int(sum(x[j]<1)),away=int(sum(x[j]==0)),
            gauss=ma(edges.T@Dlive-rho),uncompensated=ma(edges.T@naive-rho),
            decoded=ma(rec-curl),decoded_relative=diff(rec-curl),direct=diff(only-curl),
            nearest=diff(selected-curl),change_since_start=ma(rec-orig),
            initial_norm=float(norm(orig)),norm=float(norm(curl)),leg_sum_error=ma(AH-h-s*L))
    fixed=[attempt(j,Ainit,Dinit,C@Ainit) for j in range(13)]
    dynamic=[attempt(j+1,chargefield*ld(t)+C.T@Z[j+12].astype(ld),
              chargefield+C.T@Z[j].astype(ld),np.zeros(g.f,dtype=ld)) for j,t in enumerate(times)]
    # Probe the full cotangent lift, with arbitrary nonzero line flux and electric memory.
    rng=np.random.default_rng(938)
    rand=lambda n:rng.normal(size=n).astype(ld)/100
    A,delta,D=Ainit,rand(g.e),Dinit
    q,p,dq,dt=[rand(m) for _ in range(4)]
    angle=(1-x[6].astype(ld))*np.arccos(ld(0))
    c,s=np.cos(angle),np.sin(angle)
    left=A[b:]-P.T@A[:b];dl=delta[b:]-P.T@delta[:b]
    q1=c*left-s*q;q2=s*left+c*q
    p1=c*D[b:]-s*p;p2=s*D[b:]+c*p
    d1=c*dl-s*dq-q2*dt;d2=s*dl+c*dq+q1*dt
    mom=(left*p-q*D[b:])@dt
    total=D[:b]+P@(D[b:]+p)
    before=total@delta[:b]+D[b:]@dl+p@dq
    after=total@delta[:b]+p1@d1+p2@d2-mom
    return dict(index=i,sites=g.n,faces=g.f,lines=m,legs=len(owner),permanent_charge=ma(rho),
        one_form_error=float(abs(before-after)),without_momentum=float(abs(before-after-mom)),
        static=fixed,dynamic=dynamic)

if __name__=='__main__':
    v,w=map(lambda x:Path(x).resolve(),sys.argv[1:])
    dump(w/'magnet.json',dict(routing=check(v,w,159),modes=[nullspace(w,i) for i in [152,153,158,159,160,161]]))
