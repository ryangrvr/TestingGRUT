"""Grow d-colour supports and derive neutral charge energies from local flux."""
import argparse
from collections import deque
from dataclasses import dataclass
import hashlib
import json
from math import ceil, log, cosh, exp, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ive, ellipkm1
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import cg

ROOT=Path(__file__).resolve().parent
PARENT=ROOT.parent/'grut_disorder_organization_20261210'
sys.path.insert(0,str(PARENT))
from development import GrowingRecords
MU=.5


class DRecords:
    """Dimension-parametric replay of the parent's local path-completion law."""
    def __init__(self,n,d,seed):
        self.n=n;self.d=d;self.seed=seed
        self.active=[False]*n;self.active[seed]=True
        self.incoming=[[-1]*d for _ in range(n)]
        self.outgoing=[[-1]*d for _ in range(n)]
        self.boundary=[[True]*d for _ in range(n)]
        self.frontier=[];self.index=[-1]*(d*n);self.count=1
        for a in range(d):self.set_frontier(seed,a,True)

    def parents(self,v,a):
        if not self.active[v] or self.outgoing[v][a]>=0:return None
        p=[(v,a)]
        for b in range(self.d):
            if b==a or self.boundary[v][b]:continue
            prev=self.incoming[v][b]
            if prev<0:raise ValueError('parent flag')
            nxt=self.outgoing[prev][a]
            if nxt<0 or self.outgoing[nxt][b]>=0:return None
            p.append((nxt,b))
        return p

    def set_frontier(self,v,a,legal):
        handle=self.d*v+a;k=self.index[handle]
        if legal and k<0:
            self.index[handle]=len(self.frontier);self.frontier.append(handle)
        elif not legal and k>=0:
            swap=self.frontier.pop()
            if k<len(self.frontier):
                self.frontier[k]=swap;self.index[swap]=k
            self.index[handle]=-1

    def attach(self,v,a,w):
        p=self.parents(v,a)
        if self.active[w] or p is None:raise ValueError('illegal addition')
        self.active[w]=True;self.count+=1
        self.boundary[w]=self.boundary[v].copy();self.boundary[w][a]=False
        for u,b in p:self.outgoing[u][b]=w;self.incoming[w][b]=u
        affected={w,*[u for u,_ in p]};level=set(affected)
        for _ in range(2):
            nxt=set()
            for i in level:
                nxt.update(j for j in self.incoming[i]+self.outgoing[i] if j>=0 and j not in affected)
            affected.update(nxt);level=nxt
        for i in sorted(affected):
            for b in range(self.d):self.set_frontier(i,b,self.parents(i,b) is not None)

    def verify(self):
        d=self.d
        directly={d*v+a for v in range(self.n) for a in range(d) if self.parents(v,a) is not None}
        assert len(directly)==len(self.frontier) and directly==set(self.frontier)
        coords={self.seed:(0,)*d};todo=[self.seed]
        for v in todo:
            for a,w in enumerate(self.outgoing[v]):
                if w<0:continue
                x=list(coords[v]);x[a]+=1;x=tuple(x)
                if w not in coords:coords[w]=x;todo.append(w)
                else:assert coords[w]==x
        assert len(coords)==self.count==self.n
        inverse={x:v for v,x in coords.items()};assert len(inverse)==self.n
        for v,x in coords.items():
            for a in range(d):
                f=list(x);f[a]+=1;b=list(x);b[a]-=1
                assert self.outgoing[v][a]==inverse.get(tuple(f),-1)
                assert self.incoming[v][a]==inverse.get(tuple(b),-1)
                assert self.boundary[v][a]==(x[a]==0)
                if x[a]>0:assert tuple(b) in inverse
        boundary=[v for v in range(self.n) if -1 in self.incoming[v]+self.outgoing[v]]
        dist={v:0 for v in boundary};todo=boundary.copy()
        for v in todo:
            for w in self.incoming[v]+self.outgoing[v]:
                if w>=0 and w not in dist:dist[w]=dist[v]+1;todo.append(w)
        return coords,inverse,dist


@dataclass
class Formed:
    n:int
    d:int
    seed:int
    incoming:np.ndarray
    outgoing:np.ndarray
    i:np.ndarray
    j:np.ndarray
    coords:dict
    inverse:dict
    dist:dict
    info:dict

    def pair(self):
        r=self.info['radius'];c=self.info['center_label']
        if r<1:return None
        x=list(self.coords[c]);y=x.copy()
        x[0]-=r//2;y[0]+=(r+1)//2
        return self.inverse[tuple(x)],self.inverse[tuple(y)]

    def incidence(self):
        m=len(self.i)
        return coo_matrix((np.r_[np.ones(m),-np.ones(m)],
                           (np.r_[self.i,self.j],np.r_[np.arange(m),np.arange(m)])),
                          shape=(self.n,m)).tocsr()


def grow(n,d,trial=0,compare_parent=False):
    random=np.random.default_rng(0x1be0c83+100*n+trial)
    unused=random.permutation(n).tolist()
    system=DRecords(n,d,unused.pop())
    original=GrowingRecords(n,system.seed) if compare_parent and d==3 else None
    ticks=0;tape=ceil(100*d*n*n*(1+log(n)))
    while unused:
        c=len(system.frontier)
        delay=int(random.geometric(c*len(unused)/(d*n*n)))
        ticks+=delay
        if ticks>tape:raise ValueError('tape exhaustion')
        v,a=divmod(system.frontier[int(random.integers(c))],d)
        w=unused.pop()
        system.attach(v,a,w)
        if original is not None:
            assert original.collision(v,a,w)
            assert original.frontier==system.frontier
    coords,inverse,dist=system.verify()
    r=max(dist.values());center=min(v for v,R in dist.items() if R==r)
    if original is not None:
        assert original.coordinates()==coords
        assert original.outgoing==system.outgoing and original.incoming==system.incoming
    incoming=np.asarray(system.incoming,dtype=np.int32)
    outgoing=np.asarray(system.outgoing,dtype=np.int32)
    i,a=np.where(outgoing>=0);j=outgoing[i,a]
    deg=np.sum(outgoing>=0,axis=1)+np.sum(incoming>=0,axis=1)
    info={'N':n,'d':d,'trial':trial,'seed':system.seed,'radius':r,
          'center_label':center,'ticks':ticks,'tape_capacity':tape,
          'edges':len(i),'cycle_rank':len(i)-n+1,
          'complete':True,'full_neighbor_fraction':float(np.mean(deg==2*d)),
          'parent_labelled_replay':original is not None}
    return Formed(n,d,system.seed,incoming,outgoing,i,j,coords,inverse,dist,info)


def solve_positive(A,b):
    precondition=diags(1/A.diagonal())
    z,info=cg(A,b,M=precondition,rtol=2e-12,atol=0,maxiter=20000)
    if info!=0:raise ValueError(f'CG status {info}')
    return z


def local_gauss(g,s,t,mu=MU):
    B=g.incidence();L=(B@B.T).tocsr();q=np.zeros(g.n);q[s]=1;q[t]=-1
    keep=np.arange(g.n)!=t
    phi=np.zeros(g.n);phi[keep]=solve_positive(L[keep][:,keep],q[keep])
    E=B.T@phi;r=float(q@phi)
    e=float(E@E)
    f=solve_positive(L+mu**2*eye(g.n,format='csr'),q)
    Es=B.T@f;p=mu**2*f
    rs=float(q@f);es=float(Es@Es+p@p/mu**2)
    # Explicit integer certificate from the same acquired path used by the probe.
    # The shortest-distance equality follows from the induced downset.
    source=s;path=np.zeros(len(g.i),dtype=int)
    edge_index={(int(v),int(w)):k for k,(v,w) in enumerate(zip(g.i,g.j))}
    count=0
    while source!=t:
        w=int(g.outgoing[source,0]);assert w>=0
        path[edge_index[(source,w)]]=1;source=w;count+=1
    assert np.array_equal(B@path,q)
    assert count==sum(abs(a-b) for a,b in zip(g.coords[s],g.coords[t]))
    return {'separation':count,'sources':[int(s),int(t)],
            'integer_electric_energy':float(path@path/2),
            'real_electric_energy':e/2,'real_resistance':r,
            'real_divergence_error':float(np.linalg.norm(B@E-q)),
            'real_energy_identity_error':abs(r-e)/abs(r),
            'screened_energy':es/2,'screened_resistance':rs,
            'screened_divergence_error':float(np.linalg.norm(B@Es+p-q)),
            'screened_energy_identity_error':abs(rs-es)/abs(rs),
            'screened_net_polarization':float(p.sum())}


def infinite_resistance(d,r,mu=0.):
    def fun(t):
        z0=ive(0,2*t);zr=ive(r,2*t)
        return 2*exp(-mu*mu*t)*z0**(d-1)*(z0-zr)
    value,error=quad(fun,0,np.inf,epsabs=2e-10,epsrel=2e-11,limit=600)
    return float(value),float(error)


def green_self(d,mu=0.):
    if mu==0 and d<=2: return None
    a,e=quad(lambda t:exp(-mu*mu*t)*ive(0,2*t)**d,0,np.inf,
             epsabs=2e-11,epsrel=2e-11,limit=600)
    return float(a)


def infinite_control():
    rows=[]
    for d in range(1,6):
        g=green_self(d);gs=green_self(d,MU)
        cases=[]
        for r in (1,2,4,8,16,32,64):
            a,e=infinite_resistance(d,r);b,f=infinite_resistance(d,r,MU)
            cases.append({'r':r,'unscreened':a,'screened':b,
                          'unscreened_quadrature_estimate':e,'screened_quadrature_estimate':f})
        rows.append({'d':d,'unscreened_limit':2*g if g is not None else None,
                     'screened_limit':2*gs,'screened_self':gs,'pairs':cases})
    return rows


def screened_delta_binding():
    rows=[]
    for d in (1,2):
        v0=green_self(d,MU)
        for g in (.1,.25,1.):
            strength=g*v0
            if d==1:
                lam=sqrt(4+strength**2)
                energy=strength**2/(lam+2)
                logeps=log(energy)
                residual=strength/sqrt(energy*(energy+4))-1
            else:
                # Exact 2D Fourier integral at spectral distance epsilon:
                # G_2(eps)=2/(pi(4+eps))*K((4/(4+eps))^2).
                def resolvent(logeps):
                    ep=exp(logeps)
                    p=ep*(8+ep)/(4+ep)**2
                    return 2/(pi*(4+ep))*ellipkm1(p)
                logeps=brentq(lambda x:strength*resolvent(x)-1,-700.,10.,xtol=1e-12)
                energy=exp(logeps)
                residual=strength*resolvent(logeps)-1
            rows.append({'d':d,'coupling':g,'screened_G0':v0,'delta_strength':strength,
                         'log_binding_energy_witness':float(logeps),
                         'binding_energy_witness_lower_bound':float(energy),
                         'pole_identity_residual':float(residual)})
    return rows


def weak_coulomb_trial():
    rows=[]
    d=3
    for g in (.1,.25,1.):
        R=128/g;nmax=ceil(12*R)
        n=np.arange(nmax+1)
        w=np.tanh(1/R)*np.exp(-2*n/R);w[1:]*=2
        kinetic=2*d*(1-1/cosh(1/R))
        def integrand(logu):
            t=R*R*exp(logu)
            val=float(w@ive(n,2*t))
            return t*val**d
        # All omitted terms in the heat kernel representation are positive.
        V,err=quad(integrand,log(1/16),log(16),epsabs=2e-11/R,epsrel=2e-9,limit=200)
        upper=kinetic-g*V
        rows.append({'coupling':g,'R':R,'kinetic':kinetic,'truncated_attraction':V,
                     'attraction_quad_error_estimate':err,
                     'rayleigh_upper_estimate':upper,'negative_trial_gate':bool(upper+10*g*err<0)})
    return rows


def run():
    cases=[]
    for d in (1,2,3,4):
        for Lside in ((8,16,32) if d<=3 else (8,12,16)):
            n=Lside**d
            G=grow(n,d,compare_parent=(d==3 and Lside==8))
            rec={'growth':G.info,'side_scale':Lside}
            pair=G.pair()
            if pair is not None:
                response=local_gauss(G,*pair)
                r=response['separation']
                u,_=infinite_resistance(d,r);s,_=infinite_resistance(d,r,MU)
                response.update({'infinite_unscreened_at_same_sep':u,'infinite_screened_at_same_sep':s,
                                 'finite_ge_infinite':bool(response['real_resistance']>=u-1e-8 and response['screened_resistance']>=s-1e-8)})
                rec['response']=response
            else:rec['response']=None
            print('formed',d,n,G.info['radius'],None if pair is None else (response['real_resistance'],response['screened_resistance']),flush=True,file=sys.stderr)
            cases.append(rec)
    infinite=infinite_control()
    binding=screened_delta_binding()
    coulomb=weak_coulomb_trial()
    return {'protocol_sha256':hashlib.sha256((ROOT/'PROTOCOL.md').read_bytes()).hexdigest(),
            'mu':MU,'grown_graphs':cases,'infinite_references':infinite,
            'screened_delta_witness':binding,'unscreened_d3_trial':coulomb,
            'gates':{'all_formed_usable':all(c['growth']['complete'] and c['response'] is not None for c in cases),
                     'local_ledger':all(max(c['response'][k] for k in ('real_divergence_error','real_energy_identity_error','screened_divergence_error','screened_energy_identity_error'))<1e-8 and abs(c['response']['screened_net_polarization'])<1e-8 for c in cases if c['response'] is not None),
                     'rayleigh_monotonicity':all(c['response']['finite_ge_infinite'] for c in cases if c['response'] is not None),
                     'line_control':all(abs(row['unscreened']-row['r'])<1e-7 for row in infinite[0]['pairs']),
                     'd3_negative_trials':all(row['negative_trial_gate'] for row in coulomb),
                     'screened_delta_poles':all(abs(row['pole_identity_residual'])<1e-10 for row in binding)}}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    text=json.dumps(run(),indent=2,allow_nan=False)+'\n'
    if args.output:args.output.write_text(text)
    else:print(text,end='')
