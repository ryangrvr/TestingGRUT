"""GRUT independent joint-patch test, issue 36. Run in a fresh directory.
python joint48.py all   # all 24 meshes, then score
python joint48.py 22 13105   # one mesh
python joint48.py score   # score the full set after individual runs
Uses NumPy and SciPy. All outputs relative to current directory.
"""
import os,csv
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'


import itertools as it, numpy as np
from math import factorial
from scipy.spatial import Delaunay
from scipy import sparse,linalg
import sys,json,time
from pathlib import Path
edge=list(it.combinations(range(5),2))
face=list(it.combinations(range(5),3))
tet=list(it.combinations(range(5),4))
normal=[tuple(i for i in range(5) if i not in f) for f in face]
biv=list(it.combinations(range(4),2))
tr=np.array([1.,1.,1.,0,0,0])
E=np.eye(6)-.5*np.outer(tr,tr)
target2=E+np.outer(tr,tr)/6
def norm(z):return float(np.linalg.norm(z))
def peak(z):return float(np.max(abs(z)))
def direction(v):
    n=np.array(v,dtype=float);n/=norm(n)
    e=linalg.null_space(n[None,:])
    z=np.column_stack([e,n])
    if np.linalg.det(z)<0:z[:,0]*=-1
    T=[]
    for i,j in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]:
        a=np.outer(z[:,i],z[:,j])
        T.append((a+a.T)/(2 if i==j else np.sqrt(2)))
    return n,z,np.array(T)
def canonical(c):
    # tuple of (vertex label, image vector) pairs, canonical up to a common translation
    c=sorted(c)
    origin=np.array(c[0][1:])
    return tuple((a[0],*map(int,np.array(a[1:])-origin)) for a in c),origin
def cover(X,L,margin=1):
    n=len(X)
    grid=np.array(list(it.product(range(-margin,margin+1),repeat=4)),dtype=int)
    points=(X[None,:,:]+grid[:,None,:]*L).reshape(-1,4)
    tri=Delaunay(points).simplices
    a=points[tri]
    sep=a[:,1:]-a[:,0:1]
    ok=np.abs(np.linalg.det(sep))>1.e-12
    C=np.linalg.solve(sep[ok],(.5*(sep[ok]**2).sum(-1))[...,None])[:,:,0]+a[ok,0]
    use=tri[ok][np.all((C>=0)&(C<L),axis=1)]
    cells=[]
    for ids in use:
        cells.append(sorted([(int(j%n),*map(int,grid[j//n])) for j in ids]))
    return cells
def labels(cells,indices,X,L):
    tab={};ids=[];centers=[]
    for c in cells:
        for loc in indices:
            q,delta=canonical([c[i] for i in loc])
            ids.append(tab.setdefault(q,len(tab)))
            centers.append(np.mean([X[c[i][0]]+L*np.array(c[i][1:]) for i in loc],axis=0))
    return np.array(ids).reshape(len(cells),-1),np.array(centers).reshape(len(cells),-1,4),list(tab)
def moments(dx):
    # exact to Taylor degree 18 for the mean over a simplex
    m=dx.shape[-1];c=dx.mean(-1);dy=dx-c[...,None]
    y=np.ones_like(dx);power=[None];hm=[np.ones_like(c)]
    out=np.ones_like(c,dtype=complex)
    for j in range(1,19):
        y=y*dy;power.append(y.sum(-1))
        hm.append(sum(power[a]*hm[j-a] for a in range(1,j+1))/j)
        out+=(1j)**j*hm[j]*factorial(m-1)/factorial(m-1+j)
    return np.exp(1j*c)*out
class Mesh:
 def __init__(self,n,seed):
    self.seed=seed;self.n=n;self.vol=n
    L=n**.25;self.L=L;self.X=X=L*np.random.default_rng(seed).random((n,4))
    cells=self.cells=cover(X,L)
    Q=self.Q=np.array([[X[u[0]]+L*np.array(u[1:]) for u in c] for c in cells])
    I,em,edges=labels(cells,edge,X,L)
    F,fm,faces=labels(cells,face,X,L)
    facets=labels(cells,tet,X,L)[0]
    self.I=I;self.F=F;self.em=em;self.fm=fm
    self.edges=edges;self.faces=faces
    self.ends=np.array([[a[0],b[0]] for a,b in edges])
    v=self.v=np.array([X[b[0]]-X[a[0]]+L*np.array(b[1:]) for a,b in edges])
    M=Q[:,1:]-Q[:,:1];V=self.V=abs(np.linalg.det(M))/24
    g=np.linalg.inv(M).transpose(0,2,1)
    g=np.concatenate([-g.sum(axis=1,keepdims=True),g],axis=1)
    G=g@g.transpose(0,2,1)
    a,b=np.array(edge).T;U=g[:,a];W=g[:,b]
    h=self.h=-.5*(U[:,:,:,None]*W[:,:,None,:]+W[:,:,:,None]*U[:,:,None,:])
    # d angles and d areas with respect to the ten squared edge lengths
    th=[];P=[];A=[];J=np.zeros((len(Q),10,10))
    d2=np.sum((Q[:,a]-Q[:,b])**2,axis=2)
    for idx,((i,j),f) in enumerate(zip(normal,face)):
        ii=G[:,i,i];jj=G[:,j,j];ij=G[:,i,j]
        def dG(u,v):return .5*(G[:,u,a]*G[:,v,b]+G[:,u,b]*G[:,v,a])
        th.append(np.arccos(np.clip(-ij/np.sqrt(ii*jj),-1,1)))
        P.append((dG(i,j)-.5*ij[:,None]*(dG(i,i)/ii[:,None]+dG(j,j)/jj[:,None]))/np.sqrt(ii*jj-ij*ij)[:,None])
        pos=[edge.index(t) for t in it.combinations(f,2)]
        l=d2[:,pos];area=np.sqrt(l.sum(1)**2-2*(l**2).sum(1))/4
        A.append(area)
        J[:,idx,pos]=(l.sum(1)[:,None]-2*l)/(16*area[:,None])
    self.A=np.stack(A,axis=1)
    self.J=J;self.P=np.stack(P,axis=1)
    H=J.transpose(0,2,1)@self.P
    self.H=(H+H.transpose(0,2,1))*.5
    self.inv=np.linalg.inv(J)
    Ha=self.inv.transpose(0,2,1)@self.H@self.inv
    self.Ha=.5*(Ha+Ha.transpose(0,2,1))
    self.info=dict(n=n,seed=seed,cells=len(Q),edges=len(edges),faces=len(faces),volume=abs(V.sum()/n-1),
       unmatched=int(sum(np.bincount(facets.ravel())!=2)),deficit=peak(np.bincount(F.ravel(),weights=np.stack(th,1).ravel())-2*np.pi),
       symmetry=peak(H-H.transpose(0,2,1))/peak(H),area_cond=float(max(np.linalg.cond(J))))
    # assemble gauge-compatible area variations once globally
    unique=self.unique=np.unique(F.ravel(),return_index=True)[1]
    self.area=self.A.ravel()[unique]
    self.corners=Q[:,np.array(face),:].reshape(-1,3,4)[unique]
 def matrices(self,q,arm):
    I=self.I;F=self.F;N=len(self.Q)
    v=self.v;ends=self.ends
    r=np.arange(len(v));a=(v@q)/2
    D=np.zeros((len(v),4*self.n),complex)
    for j in range(4):
        D[r,4*ends[:,0]+j]-=2*v[:,j]*np.exp(-1j*a)
        D[r,4*ends[:,1]+j]+=2*v[:,j]*np.exp(1j*a)
    pe=np.exp(1j*(self.em@q));pf=np.exp(1j*(self.fm@q))
    def assemble(local,rows,cols):
        return sparse.coo_matrix((local.ravel(),(np.repeat(rows,10,axis=1).ravel(),np.tile(cols,(1,10)).ravel())),shape=(1+rows.max(),1+cols.max())).tocsc()
    if arm=='length':
        K=self.H;ids=I;p=pe;ang=self.P
    else:
        K=self.Ha;ids=F;p=pf;ang=self.P@self.inv
        s,t=np.unravel_index(self.unique,F.shape)
        df=self.J[s,t,:]*pe[s,:]/pf[s,t,None]
        L=sparse.coo_matrix((df.ravel(),(np.repeat(np.arange(len(s)),10),I[s].ravel())),shape=(len(s),len(v))).tocsc()
        D=L@D
    H=assemble(np.conj(p[:,:,None])*K*p[:,None,:],ids,ids)
    delta=assemble(-np.conj(pf[:,:,None])*ang*p[:,None,:],F,ids)
    return H,D,ids,p,delta
 def source(self,q,T,arm,ids,p):
    phi=moments(self.Q@q)
    R=np.einsum('neij,pij->nep',self.h,T,optimize=True)
    if arm=='area':R=self.inv.transpose(0,2,1)@R
    source=np.zeros((1+ids.max(),len(T)),complex)
    np.add.at(source,ids, R*(self.V*phi)[:,None,None]*np.conj(p[:,:,None]))
    return source
 def normals(self,z):
    x=self.corners@z;u=x[:,1]-x[:,0];v=x[:,2]-x[:,0]
    B=[]
    for i,j in biv:
        k,l=[s for s in range(4) if s not in (i,j)]
        B.append((-1)**(i+j-1)*(u[:,k]*v[:,l]-u[:,l]*v[:,k]))
    return np.stack(B,axis=1)/(2*self.area[:,None])


def weyl(C):
    R=np.zeros((4,4,4,4,C.shape[-1]),dtype=C.dtype)
    for a,(i,j) in enumerate(biv):
        for b,(k,l) in enumerate(biv):
            for x,y,sgn in [(i,j,1),(j,i,-1)]:
                R[x,y,k,l]=sgn*C[a,b];R[x,y,l,k]=-sgn*C[a,b]
    Ric=np.einsum('abacs->bcs',R);sc=np.trace(Ric,axis1=0,axis2=1)
    I=np.eye(4);W=C.copy()
    for a,(i,j) in enumerate(biv):
        for b,(k,l) in enumerate(biv):
            W[a,b]-=.5*(I[i,k]*Ric[j,l]-I[i,l]*Ric[j,k]-I[j,k]*Ric[i,l]+I[j,l]*Ric[i,k])
            if a==b:W[a,b]+=sc/6
    return W,Ric
def target():
    Y=np.zeros((6,6,6));e=np.eye(3)
    for j,(a,b) in enumerate([(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]):
        X=(np.outer(e[a],e[b])+np.outer(e[b],e[a]))/(2 if a==b else np.sqrt(2))
        for i,m in enumerate([2,4,5]):
            for l,d in enumerate([2,4,5]):Y[m,d]+=X[i,l]*E[j]
    return Y
goal=target()
def op(A):return float(np.linalg.norm(A,2))
def solveq(H,D,J):
    # balanced QR basis for the displacement kernel and Hermitian augmented solve
    H=H.toarray()
    scale=np.max(abs(H),axis=0)**(-.5)
    A=scale[:,None]*H*scale[None,:]
    A=(A+A.conj().T)/2
    B,R=linalg.qr(D/scale[:,None],mode="economic")
    a=np.block([[A,B],[B.conj().T,np.zeros(R.shape)]])
    b=np.vstack([J*scale[:,None],np.zeros((len(R),len(J.T)))])
    lu=linalg.lu_factor(a)
    s=linalg.lu_solve(lu,b)
    for _ in range(2):s+=linalg.lu_solve(lu,b-a@s)
    x=scale[:,None]*s[:len(H)]
    return x,dict(solve=peak(H@x-J)/peak(J),source=peak(D.conj().T@J)/(peak(J)*peak(D)),gauge=peak(H@D)/(peak(H)*peak(D)),minpivot=float(min(abs(np.diag(lu[0])))))

def difference(X,Y):return norm(X-Y)/max(norm(Y),1.e-27)
def metrics(Y):
    # The full bivector operator is scored raw. For the Weyl diagnostic use the
    # algebraic Riemann part and report loss of pair symmetry/Bianchi separately.
    R=(Y+Y.swapaxes(0,1))*.5
    star=np.zeros((6,6))
    for i,(a,b) in enumerate(biv):
        comp=tuple(v for v in range(4) if v not in (a,b))
        star[i,biv.index(comp)]=(-1)**(a+b-1)
    four=np.einsum('abs,ab->s',R,star)/6
    R=R-star[:,:,None]*four
    W,Ric=weyl(R);W0,Ric0=weyl(goal)
    return dict(curv=difference(Y,goal),weyl=difference(W,W0),ricci=difference(Ric,Ric0),
                nonriem=norm(Y-R)/norm(goal),pair=norm(Y-Y.swapaxes(0,1))/norm(goal),fourform=norm(four))
def read_def(o,q,z,turns):
    N=o.normals(z)
    phase=moments((o.corners-o.corners.mean(1,keepdims=True))@(-q))
    return np.einsum('fa,fb,fs->abs',N,N,turns*((o.area*phase)[:,None]/(2*o.vol)),optimize=True)

def lift(R):
    # Each transverse metric basis tensor occupies the (an,bn) block only.
    return np.einsum('abi,is->abs',goal,np.linalg.solve(E,R))

def invert(A):
    # Long double Gauss-Jordan on batches of small matrices, with pivoting
    m,n,_=A.shape;z=np.arange(m)
    X=np.concatenate([A.copy(),np.tile(np.eye(n,dtype=A.dtype),(m,1,1))],axis=2)
    for i in range(n):
        r=np.argmax(abs(X[:,i:,i]),axis=1)+i
        X[z,i],X[z,r]=X[z,r].copy(),X[z,i].copy()
        X[:,i]/=X[:,i,i,None]
        c=X[:,:,i].copy();c[:,i]=0
        X-=c[:,:,None]*X[:,None,i,:]
    return X[:,:,n:]
def rebuild(o):
    # Invert the squared-line-element map in symmetric coordinates.
    t=np.longdouble;Q=o.Q.astype(t)
    pairs=list(it.combinations_with_replacement(range(4),2))
    delta=np.stack([Q[:,a]-Q[:,b] for a,b in edge],axis=1)
    obs=np.stack([delta[:,:,a]*delta[:,:,b]*(1+(a!=b)) for a,b in pairs],axis=2)
    R=invert(obs)
    h=np.zeros((len(Q),10,4,4),dtype=t)
    for u,(a,b) in enumerate(pairs):h[:,:,a,b]=h[:,:,b,a]=R[:,u,:]
    # Direct derivative of area using the orthogonal projector onto each triangle
    J=np.zeros((len(Q),10,10),dtype=t)
    # Plane normals via the dual of the augmented barycentric matrix
    W=invert(np.concatenate([Q,np.ones((len(Q),5,1),dtype=t)],axis=2))[:,:4,:].transpose(0,2,1)
    W/=np.sqrt((W**2).sum(-1))[:,:,None]
    P=np.zeros_like(J)
    for idx,((a,b,c),(i,j)) in enumerate(zip(face,normal)):
        X=Q[:,[b,c]]-Q[:,[a]]
        G=X@X.transpose(0,2,1)
        area=np.sqrt(G[:,0,0]*G[:,1,1]-G[:,0,1]**2)/2
        proj=X.transpose(0,2,1)@invert(G)@X
        J[:,idx,:]=np.einsum('cij,ceij->ce',proj,h)*area[:,None]/2
        ui=W[:,i];uj=W[:,j]
        p=(ui*uj).sum(1)
        def contraction(u,v):return np.einsum('ci,ceij,cj->ce',u,h,v)
        # d acos(-ui.uj), with normalized normals in perturbed inverse metric
        d=-contraction(ui,uj)+p[:,None]*(contraction(ui,ui)+contraction(uj,uj))/2
        P[:,idx,:]=d/np.sqrt(1-p**2)[:,None]
    inv=invert(J);K=P@inv
    info=dict(bits=int(np.finfo(t).nmant+1),symmetry=peak(K-K.transpose(0,2,1))/peak(K),
              dJ=difference(J,o.J),dh=difference(h,o.h),dP=difference(P,o.P),dHa=difference(K,o.Ha))
    o.J=J.astype(float);o.P=P.astype(float);o.h=h.astype(float);o.inv=inv.astype(float)
    o.Ha=K.astype(float)
    return info

def rng(xx):
    x=np.array(xx)
    return [float(np.min(x)),float(np.max(x))]
def valid(m,d):
    return bool(m['unmatched']==0 and m['volume']<1e-9 and m['deficit']<1e-7 and d['source']<1e-7 and d['gauge']<1.e-7 and d['solve']<1e-6)

def stencil(o):
    stars=[[] for _ in o.edges]
    for c,v in enumerate(o.cells):
        for i,(a,b) in enumerate(edge):
            origin=v[a][1:]
            verts=tuple((r[0],*(x-y for x,y in zip(r[1:],origin))) for r in v)
            assert (verts[a],verts[b])==o.edges[o.I[c,i]]
            stars[o.I[c,i]].append((c,i,verts))
    values=[];diffs=[];rows=[];cols=[];stats=[]
    for eid,star in enumerate(stars):
        etab={};ftab={};segments=[];tri=[]
        for c,i,vs in star:
            idx=[]
            for j,(a,b) in enumerate(edge):
                u=(vs[a],vs[b])
                if u not in etab:
                    etab[u]=len(segments)
                    seg=o.Q[c,a]-o.Q[c,b]
                    segments.append(seg@seg)
                idx.append(etab[u])
            for j,f in enumerate(face):
                corners=tuple(vs[z] for z in f)
                if corners in ftab:continue
                ftab[corners]=len(tri)
                tri.append((c,i,j,idx))
        # Measure each physical triangle once, irrespective of incidence count
        ls=np.array(segments)
        b=np.zeros((len(tri),len(ls)))
        for r,(c,i,j,idx) in enumerate(tri):
            b[r,idx]=o.J[c,j]*ls[idx]/o.A[c,j]
        target=np.zeros(len(ls));t=etab[o.edges[eid]];target[t]=1
        z,_,rank,sv=linalg.lstsq(b.T,target,cond=max(b.shape)*np.finfo(float).eps,lapack_driver='gelsd')
        stats.append((len(ls),len(tri),len(ls)-rank,sv[0]/sv[-1],norm(z),norm(b.T@z-target)))
        for zi,(c,i,j,idx) in zip(z,tri):
            rows.append(eid);cols.append(o.F[c,j]);diffs.append(o.fm[c,j]-o.em[c,i])
            values.append(ls[t]*zi/o.A[c,j])
    keys=['edges','triangles','lost','condition','weight','row_error']
    return (np.array(values),np.array(diffs),np.array(rows),np.array(cols)),{k:rng(v) for k,v in zip(keys,zip(*stats))}
def sample_joint(o,st,k,axis):
    n,z,T=direction(axis);q=n*k
    Hl,Dl,ids,pe,dt=o.matrices(q,'length')
    Jl=o.source(q,T,'length',ids,pe)
    H,D,ids,p,da=o.matrices(q,'area')
    s,t=np.unravel_index(o.unique,o.F.shape)
    df=o.J[s,t,:]*pe[s,:]/p[s,t,None]
    L=sparse.coo_matrix((df.ravel(),(np.repeat(np.arange(len(s)),10),o.I[s].ravel())),shape=(len(s),len(o.v))).tocsc()
    val,ds,rows,cols=st
    M=sparse.coo_matrix((val*np.exp(1j*(ds@q)),(rows,cols)),shape=L.shape[::-1]).tocsc()
    j=M.conj().T@Jl
    x,checks=solveq(H,D,j)
    R=j.conj().T@x*(k*k/(4*o.vol))
    Y=read_def(o,q,z,dt@(M@x))
    raw=read_def(o,q,z,da@x)
    info=dict(k=k,axis=axis,**checks,response=op(R-E),alt=op(R-target2),tidal=metrics(Y),raw=metrics(raw),
                left=op((M@L).toarray()-np.eye(len(o.v))),lift=difference(Y,lift(R)),
                direct=peak(da@x+j)/peak(j),hermitian=op(R-R.conj().T))
    return info,dict(R=R,Y=Y,raw=raw)
def joint(n,s):
    o=Mesh(n,s);meta=rebuild(o);st,stats=stencil(o)
    print(n,s,stats,flush=True);rows=[];db={}
    for j,axis in enumerate([[0,0,0,1],[1,2,3,4]]):
        for k in [.1,.05,.025]:
            info,fields=sample_joint(o,st,k,axis)
            rows.append(info);db.update({f'{j}_{k}_{r}':a for r,a in fields.items()})
            print(j,k,*['%.5g'%info[t] for t in ['response','solve','left','direct']],flush=True)
    np.savez_compressed(f'joint_{n}_{s}.npz',**db)
    Path(f'joint_{n}_{s}.json').write_text(json.dumps(dict(mesh=o.info,meta=meta,patches=stats,rows=rows)))

groups={'9700':[(11+2*i,9701+i) for i in range(8)],
        '11500':[(12+2*i,11501+i) for i in range(8)],
        '13100':[(10+3*i,13101+i) for i in range(8)]}

def group(tag):
    data=[json.loads(Path(f'joint_{n}_{s}.json').read_text()) for n,s in groups[tag]]
    out=dict(edges=sum(m['mesh']['edges'] for m in data))
    out['quality']={k:max(m['mesh'][k] for m in data) for k in ['unmatched','volume','deficit','area_cond']}
    out['patches']={k:rng(np.array([d['patches'][k] for d in data]).ravel()) for k in data[0]['patches']}
    out['checks']={k:max(v[k] for d in data for v in d['rows']) for k in ['gauge','source','solve','direct','lift','left','hermitian']}
    records=[]
    for d in data:
        m=d['mesh']
        for a in (0,1):
            q={r['k']:r for r in d['rows'] if r['axis'][0]==a}
            assert len(q)==3
            u=q[.1];r=q[.025]
            ok=all(valid(m,v) and v['left']<1e-7 for v in q.values()) and d['patches']['lost'][1]==0
            ratio=u['response']/r['response'];cur=r['tidal'];f=u['tidal']['curv']/cur['curv']
            rp=r['response']<.03 and r['alt']>=.1 and ratio>=4
            cp=cur['curv']<.03 and cur['weyl']<.03 and f>=4
            records.append(dict(cohort=tag,n=m['n'],seed=m['seed'],axis=a,valid=ok,response=r['response'],factor=ratio,alt=r['alt'],
                curv=cur['curv'],weyl=cur['weyl'],improvement=f,raw=r['raw']['curv'],response_pass=rp and ok,
                tidal_pass=cp and ok,combined=rp and cp and ok))
    out.update({k:rng([r[k] for r in records]) for k in ['response','factor','alt','curv','weyl','improvement','raw']})
    out.update({k:sum(int(r[k]) for r in records) for k in ['valid','response_pass','tidal_pass','combined']})
    out['misses']=[(r['n'],r['seed'],r['axis'],r['response'],r['curv'],r['valid']) for r in records if not r['combined']]
    return out,records

def score_all():
    data={};rows=[]
    for name in groups:
        v,d=group(name);data[name]=v;rows+=d
        print(name,v['edges'],v['response'],v['combined'],v['misses'],v['checks'])
    Path('joint_summary.json').write_text(json.dumps(data,indent=2))
    with open('joint_scores.csv','w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
    print('Combined',sum(t['combined'] for t in rows),'of',len(rows))
if __name__=='__main__':
    args=sys.argv[1:]
    if args==['all']:
        for part in groups.values():
            for n,s in part:joint(n,s)
        score_all()
    elif args==['score']:score_all()
    elif len(args)==2:joint(int(args[0]),int(args[1]))
    else:print(__doc__)
