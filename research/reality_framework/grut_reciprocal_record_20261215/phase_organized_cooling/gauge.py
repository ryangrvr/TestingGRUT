"""Recover a fixed test field on moving histories. No Maxwell force is inferred."""
from setup_chart import *
import scipy.sparse as sp
ld=np.longdouble
def ma(a):return float(np.max(np.abs(a)))
def encode(p,w,i,tags):
    g,b,z=graph(p,i)
    f=w/'core'
    perm=np.fromfile(f/'order',np.int32)
    m=json.loads((w/'chart.json').read_text())['core_pilots']
    ids=perm[-m:];routes=[r[0] for r in paths(g,b)]
    raw=[routes[j-b] for j in ids];l=np.array(list(map(len,raw)))
    assert np.array_equal(l,np.fromfile(f/'length',np.int32))
    idx=np.concatenate(raw);owner=np.repeat(np.arange(m),l)
    offset=np.cumsum(l)-l
    active,inv=np.unique(abs(idx)-1,return_inverse=True)
    P=sp.csr_matrix((np.sign(idx).astype(ld),(inv,owner)),shape=(len(active),m))
    C=g.C.astype(ld);G=g.G.astype(ld)
    assert g.f==C.shape[0] and (G[active].T@P-G[ids].T).nnz==0
    # Change only these rows. All private interior divergences cancel pairwise.
    changed=np.r_[active,ids]
    sites=np.unique(G[changed].indices)
    faces=np.unique(C[:,ids].tocsc().indices)
    U=G[changed][:,sites].T.tocsr();V=C[faces][:,ids].tocsr()
    A=C.T@(.005*np.sin(.137*np.arange(g.f))).astype(ld)
    psi=np.zeros(g.n,dtype=ld);psi[g.i[ids[0]]]=ld(1)/32
    D=G@psi+C.T@(.008*np.cos(.187*np.arange(g.f))).astype(ld)
    rho=G.T@(G@psi)
    h=P.T@A[active];L=A[ids]-h
    d=D[ids];base=D[active]
    err=G.T@D-rho
    rows={}
    for tag in tags:
        x=np.fromfile(w/(tag+'.x')).reshape(-1,m)
        assert len(x) in [900,901] and np.min(x)==0 and np.max(x)==1
        dev=np.zeros(6)
        for row in x:
            theta=(1-row.astype(ld))*np.arccos(ld(0))
            c,s=np.cos(theta),np.sin(theta)
            leg=np.sign(idx)*A[abs(idx)-1]+(s*L/l)[owner]
            direct=h+c*L
            a=h+c*(direct-h)+s*(np.add.reduceat(leg,offset)-h)
            # sum the terminal leg displacements with the direct one
            delta=(c*d+s*d)-d
            comp=(base+P@((1-c-s)*d))-base
            dev=np.maximum(dev,[ma(V@(a-A[ids])),ma(err[sites]+U@np.r_[comp,delta]),
                    ma(V@(direct-A[ids])),ma(U[:,len(active):]@delta),
                    ma(a-A[ids]),ma(np.add.reduceat(leg,offset)-h-s*L)])
        rows[tag]=dict(samples=len(x),moving_samples=int((x<1).sum()),
                 curl=dev[0],gauss=max(ma(err),dev[1]),direct_only=dev[2],
                 uncompensated=dev[3],edge=dev[4],leg=dev[5])
    return dict(chart=i,faces=g.f,incident_faces=len(faces),nonzero_charge=ma(rho),lines=m,rows=rows)
if __name__=='__main__':
    p,w=map(lambda a:Path(a).resolve(),sys.argv[1:3])
    tags=['A96','B96','C96','Acold96','quiet96','continuous96']
    out=[encode(p,w,169,tags),encode(p,w/'second',162,['quiet96'])]
    dump(w/'gauge.json',out)
    for a in out:print(a['chart'],a['faces'],max(v['gauss'] for v in a['rows'].values()))
