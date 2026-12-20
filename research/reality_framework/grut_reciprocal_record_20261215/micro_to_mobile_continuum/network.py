"""Exact small oscillations of the completed finite Hamiltonian at held shear.
No imports of a continuum spectrum, speed, pressure or equilibrium equation.
"""
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import cg

def D(a):return sp.diags(a,format="csr")
def csr(row,col,val,shape):
    s=sp.csr_matrix((val,(row,col)),shape=shape)
    s.eliminate_zeros();s.sort_indices()
    return s

def solve(A,b,rtol=3e-12):
    y,flag=cg(A,b,rtol=rtol,atol=1e-16,maxiter=6000,M=D(1/A.diagonal()))
    assert flag==0,flag
    return y

def grad(i,j,n):
    m=len(i)
    return csr(np.repeat(np.arange(m),2),np.c_[i,j].ravel(),np.tile([-1.,1.],m),(m,n))

class Graph:
    def __init__(self,folder,seed):
        path=Path(folder)/("s"+str(seed));self.seed=seed
        with path.open() as fp:
            n,e,t,f=map(int,fp.readline().split());fp.readline()
            edges=np.loadtxt(fp,max_rows=e,dtype=int)
            self.tiles=np.loadtxt(fp,max_rows=t,dtype=int)
            faces=np.loadtxt(fp,max_rows=f,dtype=int)
        self.n=n;self.e=e;self.f=f
        self.i,self.j,self.axis,self.marks=edges[:,:4].T
        self.G=grad(self.i,self.j,n)
        self.L=self.G.T.tocsr()@self.G
        self.deg=self.L.diagonal()
        # Coordinates are reconstructed after growth for the probe, not for admission.
        coords=np.zeros((n,3),int);seen=np.zeros(n,bool);seen[0]=1
        for i,j,a in edges[:,:3]:
            if not seen[i]:
                assert seen[j];coords[i]=coords[j];coords[i,a]-=1;seen[i]=1
            if not seen[j]:
                coords[j]=coords[i];coords[j,a]+=1;seen[j]=1
        assert seen.all() and np.array_equal(self.G@coords,np.eye(3)[self.axis])
        self.X=coords[:,0].astype(float)
        self.xe=self.X[self.i]+.5*(self.axis==0)
        # Last four columns e, f, left, right. Face orientation exactly as in support.hpp.
        a,b,l,r=faces[:,-4:].T
        h=self.axis[a];v=self.axis[l]
        sign=np.where((h+1)%3==v,1.,-1.)
        self.normal=3-h-v;self.base=self.i[a]
        C=csr(np.repeat(np.arange(f),4),np.c_[a,b,l,r].ravel(),
              (sign[:,None]*np.array([1.,-1.,-1.,1.])).ravel(),(f,e))
        F=csr(np.arange(f),self.base,np.ones(f),(f,n))
        rows=[];cols=[];vals=[]
        with Path(str(path)+".rings").open() as fp:
            for q,line in enumerate(fp):
                m,*k=map(int,line.split());assert len(k)==m
                rows.extend([q]*m);cols.extend(abs(z)-1 for z in k)
                vals.extend(1. if z>0 else -1. for z in k)
        R=csr(rows,cols,vals,(q+1,e))
        owners=csr(rows,self.i[cols],np.ones(len(rows)),(q+1,n))
        self.C=sp.vstack([C,R],format='csr')
        self.U=sp.vstack([F,owners],format='csr')
        assert (self.C@self.G).nnz==0
        self.A0=self.X[self.i]*(self.axis==1)
        self.flux=self.C@self.A0
        assert np.array_equal(self.flux[:f],(self.normal==2).astype(float))
        self.owner=self.i
        self.L0=self.L+csr([0],[0],[1.],(n,n))
    def project(self,q):
        # Remove the exact component so that the kick and detector are gauge independent.
        rhs=self.G.T@q
        q=q-self.G@solve(self.L0,rhs,5e-13)
        assert np.max(abs(self.G.T@q))<1.e-8
        return q
    def impulse(self,k,axis,phase):
        mode=(self.axis==axis)*np.cos(k*self.xe+phase)
        return self.project(mode)
    def hop(self,nu):
        # Symmetric spin-coherent sector of 54 places, f=nu/2.
        # Energy per active edge f_i+f_j-2*s_i*s_j*cos(theta_i-theta_j).
        # All pairs carry amplitude 1/18, 18 matched pairs per edge.
        f=nu/2;s2=f*(1-f);assert 0<f<1
        return D(.5*self.deg)+(1-2*f)**2/(8*s2)*self.L, (2*s2/(27**2))*self.L
    def record(self,nu,B,r):
        d=self.G@r;h=np.exp(-r)
        w=1/(self.U@h)
        P=D(w)@self.U@D(h)
        field=.5*w*(B*self.flux)**2
        load=P.T@field
        energy=nu*(np.sum(2*np.sinh(.5*r)**2)+np.sum(2*np.sinh(.5*d)**2))+sum(field)
        force=nu*(np.sinh(r)+self.G.T@np.sinh(d))+load
        H=nu*(D(np.cosh(r))+self.G.T@D(np.cosh(d))@self.G)+P.T@D(2*field)@P-D(load)
        return energy,force,H.tocsr(),P,w
    def relax(self,nu,B):
        r=np.zeros(self.n)
        for it in range(35):
            E,g,K,P,w=self.record(nu,B,r)
            if np.max(abs(g))/nu<2.e-11:return r,E,g,K,P,w
            step=solve(K,g)
            assert step@g>0
            t=1.
            if max(abs(step))>1e-5:
                while self.record(nu,B,r-t*step)[0]>E-1e-4*t*(g@step):
                    t*=.5;assert t>1e-9
            r-=t*step
        raise ValueError("record did not relax")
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
                    ring_flux_max=max(abs(self.flux[self.f:])))
    def tangent(self,nu,B):
        r,E,g,R,P,w=self.relax(nu,B)
        return Tangent(self,nu,B,r,R,P,w,float(np.max(abs(g)))/nu)

class Tangent:
    """q=(A,r,-p_chi,nu), p=(E,p_r,chi,-27 theta). H2=(q K q+p M p)/2."""
    def __init__(self,g,nu,B,r,R,P,w,err):
        self.g=g;self.nu=nu;self.B=B;self.r=r
        h=np.exp(-r);d=g.G@r;b=B*g.flux
        sr=np.zeros((g.n,3));sr[g.base,g.normal]=b[:g.f]
        S=csr(np.arange(g.e),g.i,sr[g.i,g.axis],(g.e,g.n))
        # Include the chi^2 B^2 term even where the corresponding outgoing D is absent.
        self.coverage=float(np.sum(S.data**2)/np.sum(sr**2)) if B>0 else 1.
        DB=D(h[g.i])
        X=-DB@S
        Y=D(h*(nu+np.sum(sr**2,axis=1)))+g.G.T@D(nu*h[g.i]*h[g.j])@g.G
        L=abs(g.G)
        self.V=g.C.T@D(w)@g.C
        self.F=g.C.T@D(w*b)@P
        self.H=R
        self.J=D(np.sinh(r))+g.G.T@D(.5*np.sinh(d))@L
        self.Q,self.T=g.hop(nu)
        self.Z=D(1/(nu*h*h))
        self.Qr=D(np.full(g.n,1/nu))
        self.DB,self.X,self.Y=DB,X,Y
        self.bias=np.cosh(r)-1+.5*(L.T@(np.cosh(d)-1))+.5*nu*g.deg
        self.source=g.C.T@(w*b)
        self.audit=dict(static_residual_over_nu=err,chi_momentum_coverage=self.coverage,
                        r_mean=np.mean(r),r_std=np.std(r),
                        source_rms=np.linalg.norm(self.source)/np.sqrt(g.e),
                        source_div=max(abs(g.G.T@self.source)),
                        chemical_bias_std=np.std(self.bias))
    def matrices(self,mobile):
        # Zero kinetic coefficient in the last block keeps the stock fixed when clamped.
        M=sp.bmat([[self.DB,None,self.X,None],[None,self.Qr,None,None],
                   [self.X.T,None,self.Y,None],[None,None,None,self.T if mobile else sp.csr_matrix(self.T.shape)]],format='csr')
        K=sp.bmat([[self.V,self.F,None,None],[self.F.T,self.H,None,self.J],
                   [None,None,self.Z,None],[None,self.J.T,None,self.Q]],format='csr')
        for mat in [K,M]:mat.eliminate_zeros();mat.sort_indices()
        return K,M
