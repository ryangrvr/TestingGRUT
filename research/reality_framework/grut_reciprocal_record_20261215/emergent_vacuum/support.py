"""Open support factories. Input w is a rebuild.py folder from the parent packet."""
import sys, json, math, subprocess
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from collections import Counter
ROOT=Path(__file__).resolve().parent
PARENT=ROOT.parent/'micro_to_mobile_continuum'
CC=ROOT.parent/'common_clock'
sys.path[:0]=[str(PARENT),str(CC)]
from network import Graph,grad,csr,D,solve
from loops import admit
from prepare import description

NU=10/9
ARMS=('raw','repair','cube')
def dump(path,x):
    Path(path).write_text(json.dumps(x,indent=1,allow_nan=False,
        default=lambda v:v.tolist() if hasattr(v,'tolist') else float(v))+'\n')
def xyz(g):
    # Replay signs once. Used to label source, readout and diagnostics only.
    pos=np.zeros((g.n,3),int);next_id=1
    for i,j,d in zip(g.i,g.j,g.axis):
        if max(i,j)==next_id:
            pos[next_id]=pos[min(i,j)]
            pos[next_id,d]+=1 if j>i else -1
            next_id+=1
    assert next_id==g.n and np.array_equal(g.G@pos,np.eye(3)[g.axis])
    return pos

def make_table(g):
    port=np.full((g.n,6),-1)
    port[g.i,2*g.axis]=g.j;port[g.j,2*g.axis+1]=g.i
    assert (port>=0).sum()==2*g.e
    return port

def complete(g):
    # Positive ports only. Different lateral ports guarantee independent paths.
    p=make_table(g);adds=[];rounds=[];inspected=0
    while True:
        update=[]
        for a in range(g.n):
            for d in (0,2,4):
                if p[a,d]>=0:continue
                hit=[]
                for b in range(6):
                    if b//2==d//2:continue
                    v=a
                    for h in [b,d,b^1]:
                        v=p[v,h]
                        if v<0:break
                        inspected+=1
                    if v>=0:hit.append(v)
                if len(hit)>=2:
                    assert len(set(hit))==1 and p[hit[0],d^1]<0
                    update.append((a,d,hit[0],len(hit)))
        if not update:break
        for i,d,j,v in update:
            assert p[i,d]==p[j,d^1]==-1
            p[i,d]=j;p[j,d^1]=i
        rounds.append(len(update));adds.extend(update)
    return adds,rounds,inspected

def local_rings(g,new,p):
    # Search only squares all of whose vertices are one hop or less from the ring.
    incident=[[] for _ in range(new.n)]
    faces=[]
    for z in range(new.f):
        l,h=new.C.indptr[z:z+2]
        keys=new.C.indices[l:h].tolist()
        ends=set(new.i[keys])|set(new.j[keys])
        faces.append((ends,dict(zip(keys,map(int,new.C.data[l:h])))))
        for v in ends:incident[v].append(z)
    keep=[];tested=0
    for z in range(g.f,g.C.shape[0]):
        l,h=g.C.indptr[z:z+2];keys=g.C.indices[l:h].tolist()
        ring=dict(zip(keys,map(int,g.C.data[l:h])))
        ends=set(g.i[keys])|set(g.j[keys])
        hood=ends|set(p[list(ends)].ravel());hood.discard(-1)
        candidates=sorted(set(y for i in hood for y in incident[i]))
        basis={}
        for y in candidates:
            vertices,row=faces[y]
            if vertices.issubset(hood):
                admit(basis,row.copy());tested+=1
        if admit(basis,ring):keep.append(z-g.f)
    return keep,tested

def prep(w,n,policy=complete):
    c=json.loads((w/'audit.json').read_text())['selected'][str(n)]
    g=Graph(w,c)
    edges,counts,inspected=policy(g)
    full=w/f'srep{n}'
    stream=w/f'rep{n}.txt'
    stream.write_text((w/f's{c}0.txt').read_text()+''.join('%d %d %d %d\n'%r for r in edges))
    description(stream,full)
    src=(w/f's{c}.rings').read_text()
    side=w/f'srep{n}.rings';side.write_text(src)
    before=Graph(w,'rep'+str(n))
    keep,tested=local_rings(g,before,make_table(before))
    lines=src.splitlines(keepends=True)
    # Graph constructor needs a nonempty .rings file. Empty case handled in read().
    side.write_text(''.join(lines[i] for i in keep))
    h=read(w,n,'repair')
    assert h.f>=g.f+(2 if policy is complete else 1)*len(edges)
    assert np.array_equal(h.i[:g.e],g.i) and np.array_equal(h.j[:g.e],g.j)
    # An exact integer test on a superposition of all loop currents.
    E=g.C.T@((np.arange(g.C.shape[0])*101)%37-18)
    ep=np.pad(E,(0,h.e-g.e))
    assert max(abs(h.G.T@ep))==0
    # Every intermediate graph also conserves charge by zero extension.
    return dict(rounds=counts,added=len(edges),traversed_one_way=inspected,
                squares_inspected=tested,retired=len(lines)-len(keep),electric_gauss=0.,
                fixed_stock_sites=n,additional_link_variables=h.e-g.e)

class OpenGraph(Graph):
    # Same weak-field calibration as the parent. An empty set of extra loops has maximum zero here.
    def static(self,nu):
        # E(B)/N = c2 B^2/2 - c4 B^4/8 + ... . The field order is even.
        _,_,K,P,w=self.record(nu,0.,np.zeros(self.n))
        rhs=P.T@(w*self.flux**2)
        dx=solve(K,rhs)
        c2=np.mean(rhs);c4=rhs@dx/self.n
        b=np.sqrt(c2/c4)
        small=.02*b
        r,E,*_=self.relax(nu,small)
        c4_fd=(c2*small**2/2-E/self.n)*8/small**4
        assert abs(c4_fd/c4-1)<.002
        return dict(c2=c2,c4=c4,b=b,local_b=np.sqrt(c2/np.mean(dx)),c4_fd=c4_fd,
                    active_xy=int(sum(self.normal==2)),extra_loops=len(self.flux)-self.f,
                    ring_flux_max=max(abs(self.flux[self.f:]),default=0.))
def basic(i,j,axis,n,coor,normal,base,C):
    g=OpenGraph.__new__(OpenGraph);g.seed='cube';g.n=n;g.e=len(i);g.f=len(base)
    g.i=i;g.j=j;g.axis=axis;g.G=grad(i,j,n);g.L=g.G.T.tocsr()@g.G
    g.deg=g.L.diagonal();g.L0=g.L+csr([0],[0],[1.],(n,n))
    g.normal=normal;g.base=base;g.C=C;g.owner=i;g.X=coor[:,0].astype(float)
    g.xe=g.X[i]+.5*(axis==0);g.A0=g.X[i]*(axis==1)
    g.U=csr(np.arange(g.f),base,np.ones(g.f),(g.f,n));g.flux=C@g.A0
    assert (C@g.G).nnz==0 and np.array_equal(g.flux,(normal==2).astype(float))
    g.pos=coor
    return g
def cube(L):
    n=L**3;X=np.indices((L,)*3).reshape(3,-1).T
    i,d=np.where(X<L-1);steps=np.array([L*L,L,1]);j=i+steps[d]
    ids=np.full_like(X,-1);ids[i,d]=np.arange(len(i))
    p=np.arange(3);h=(p+1)%3;v=(p+2)%3
    a,o=np.where((X[:,h]<L-1)&(X[:,v]<L-1))
    keys=np.c_[ids[a,h[o]],ids[a+steps[h[o]],v[o]],ids[a+steps[v[o]],h[o]],ids[a,v[o]]]
    assert min(keys.ravel())>=0
    C=csr(np.repeat(np.arange(len(a)),4),keys.ravel(),np.tile([1.,1.,-1.,-1.],len(a)),(len(a),len(i)))
    return basic(i,j,d,n,X-L//2,o,a,C)

def read(w,n,arm):
    w=Path(w)
    if arm=='cube':return cube(round(n**(1/3)))
    seed=json.loads((w/'audit.json').read_text())['selected'][str(n)] if arm=='raw' else 'rep'+str(n)
    if (w/f's{seed}.rings').stat().st_size==0:
        # Use a disposable copy with a dummy ring to parse the square rows.
        import tempfile, shutil
        with tempfile.TemporaryDirectory() as folder:
            shutil.copy(w/f's{seed}',Path(folder)/f's{seed}')
            (Path(folder)/f's{seed}.rings').write_text('2 1 -1\n')
            g=OpenGraph(folder,seed)
            g.C=g.C[:g.f];g.U=g.U[:g.f];g.flux=g.flux[:g.f]
    else:g=Graph(w,seed)
    g.pos=xyz(g)
    return g

def gap(g):
    vals,v=eigsh(g.L,k=3,which='SM',tol=1e-9,v0=np.cos(.213*np.arange(g.n)))
    assert abs(vals[0])<1e-10 and np.max(np.linalg.norm(g.L@v-v*vals,axis=0))<1e-8
    return math.sqrt(vals[1])

def spatial(g):
    # Same-site set comparison, excluding absent neighbors outside the occupied chart.
    p=make_table(g);xyz=g.pos
    at={tuple(x):i for i,x in enumerate(xyz)};assert len(at)==g.n
    shifts=np.eye(3,dtype=int)
    ends=np.array([[at.get(tuple(x+d),-1) for d in shifts] for x in xyz])
    open_bonds=(ends>=0)&(p[:,::2]<0)
    # Correlation of incident missing-link counts at observed sites.
    z=open_bonds.sum(axis=1)+np.bincount(ends[open_bonds],minlength=g.n)
    y=z-z.mean();sd=y@y/g.n
    reps=[];prs=[]
    if sd>0:
        for r in range(1,9):
            a,b=np.array([(i,j) for i,x in enumerate(xyz) for d in shifts
                    if (j:=at.get(tuple(x+r*d),-1))>=0]).T
            reps.append(float(y[a]@y[b]/(len(a)*sd)));prs.append(len(a))
    return dict(n=g.n,E=g.e,F=g.f,extra=g.C.shape[0]-g.f,
        lengths=dict(sorted(Counter(np.diff(g.C.indptr).tolist()).items())),extents=np.ptp(xyz,0),
        missing=int(open_bonds.sum()),missing_mean=z.mean(),variance=sd,
        corr=reps,pairs=prs,first_below_exp=next((i+1 for i,r in enumerate(reps) if r<=np.exp(-1)),None),
        full_degree=int((g.deg==6).sum()),gap=gap(g))

if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();rows={}
    for n in [4096,32768]:
        rows[n]=dict(ledger=prep(w,n))
        for arm in ARMS:
            g=read(w,n,arm);rows[n][arm]=spatial(g)
            print(n,arm,rows[n][arm],flush=True)
    dump(w/'supports.json',rows)
