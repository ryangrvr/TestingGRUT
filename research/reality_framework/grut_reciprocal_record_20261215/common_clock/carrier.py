"""Exact counting, kinetic alternatives, charge transport and response constraints."""
import argparse, itertools, json, math
from fractions import Fraction
from pathlib import Path
from math import comb, exp, sqrt
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

C=18
eps=1/27
def avail(m,n):
    return Fraction(comb(C-n,m),comb(C,m))
def enumerate_slots(m):
    masks=[sum(1<<i for i in x) for x in itertools.combinations(range(C),m)]
    result={}
    for n in range(5,12):
        counts=[0]*(min(m,n)+1)
        for mask in masks:counts[(mask & ((1<<n)-1)).bit_count()]+=1
        assert sum(counts)==len(masks)
        assert counts==[comb(n,j)*comb(C-n,m-j) for j in range(len(counts))]
        assert Fraction(counts[0],len(masks))==avail(m,n)
        soft={eta:sum(x*exp(-eta*j) for j,x in enumerate(counts))/len(masks)
              for eta in (0,1,2,4,8)}
        result[n]=dict(hard=str(avail(m,n)),finite=soft,independent=(1-m/C)**n,
                       constant_matched_at_5=float(avail(m,5)))
    return result

def exchange(m,n=5):
    # Unit nu. One pair exchanges at rate nu/(C-1). States count marked occupants.
    J=min(m,n)+1
    assert m+n<=C
    q=np.zeros((J,J))
    for j in range(J):
        if j+1<J:q[j,j+1]=(n-j)*(m-j)/(C-1)
        if j:q[j,j-1]=j*(C-n-m+j)/(C-1)
        q[j,j]=-q[j].sum()
    pi=np.array([comb(n,j)*comb(C-n,m-j) for j in range(J)])/comb(C,m)
    assert np.max(abs(pi@q))<2e-15 and abs(sum(pi)-1)<1e-14
    tau=(C-1)/C
    assert np.allclose(q@np.arange(J),-(np.arange(J)-m*n/C)/tau)
    wait={t:exp(-2)*expm(t*tau*q)[0,0]**2 for t in [0,.1,.5,1,2,5,10,50]}
    alpha=.1*exp(-2)
    fast=1/(alpha*pi[0]**2)
    assert abs(wait[50]*fast*.1-1)<1.e-11
    QQ=np.kron(q,np.eye(J))+np.kron(np.eye(J),q)
    # The mean given an ordinary, equilibrium initial state. Killing only at (0,0).
    # Return-time formula from the Poisson equation, also checked by direct solve.
    p=np.kron(pi,pi)
    source=-np.ones(J*J);source[0]+=1/p[0]
    correction=np.linalg.solve(QQ+np.outer(np.ones(J*J),p),source)
    lag=float(-correction[0])
    kinetics={}
    for nu in (.001,.01,.1,1.,10.):
        op=-nu*QQ
        op[0,0]+=alpha
        mean=float(p@np.linalg.solve(op,np.ones(J*J)))
        assert abs(mean/(fast+lag/nu)-1)<1.e-7
        kinetics[nu]=dict(mean=fast+lag/nu,ratio=1+lag/(nu*fast))
    return dict(marks=n,units_tau=tau,fresh_attempt=wait,mean_fast=fast,mean_live=kinetics)

def transfer():
    # Column endpoints, head minus tail. Ordered e, f, left, right.
    def incidence(t):
        return np.array([np.eye(4,dtype=int)[b]-np.eye(4,dtype=int)[a] for a,b in t]).T
    ref=incidence([(0,1),(2,3),(0,2),(1,3)])
    now=incidence([(0,3),(2,1),(0,2),(1,3)])
    I=np.eye(4,dtype=int)
    U=I.copy()
    U[3,:2]=[-1,1]
    V=2*I-U
    cycle=np.array([1,-1,-1,1])
    assert np.array_equal(V@U,I) and np.array_equal(U@V,I)
    assert np.array_equal(now@U,ref) and np.array_equal(now@U@cycle,np.zeros(4))
    assert (U@cycle@V.T==cycle).all() and (U.T@V.T==I).all()
    assert np.max(abs(now@cycle))==2
    # Independent finite label-space obstruction, including divergence-free examples on a larger graph.
    flux=np.array([1,-1,0,-1])
    return dict(matrix=U.tolist(),inverse=V.tolist(),reference_cycle=cycle.tolist(),
                new_cycle=(U@cycle).tolist(),wrong_incidence=(now@cycle).tolist(),
                boundary_input=flux.tolist(),boundary_image=(U@flux).tolist())

def poles(m):
    k=B=1.
    b2=3*m*eps
    inertia=3*m/27
    f=m/C
    omega=sqrt(b2/inertia)
    # V'(r)=0 for the actual magnetic preparation, D=0.
    r=brentq(lambda r:.5*B**2*exp(r)+b2*math.sinh(r),-8,1,xtol=1e-15)
    u=exp(r)
    mu2=(.5*B*B*u+b2*math.cosh(r))/inertia
    g=B*sqrt(u/inertia)
    # Two Hamiltonians in x, Q, p, P order, including the momentum coupling.
    J=np.zeros((4,4))
    J[:2,2:]=np.eye(2);J[2:,:2]=-np.eye(2)
    blocks=[]
    for i,j,c in [(0,1,k*g),(2,1,-g)]:
        mat=np.diag([k**2,k**2+mu2,1.,1.])
        mat[i,j]=mat[j,i]=c
        gen=J@mat
        eig=np.linalg.eigvals(gen)
        assert max(abs(eig.real))<1.e-12
        freq=np.sort(eig.imag)[2:]
        # Project the initial momentum kick onto the upper spectral subspace.
        upper=(-gen@gen-freq[0]**2*np.eye(4))/(freq[1]**2-freq[0]**2)
        weight=(gen@upper)[0,2]
        assert np.allclose(freq**2,k*k+.5*(mu2+np.array([-1,1])*sqrt(mu2**2+4*g*g*k*k)),rtol=1e-13,atol=1e-14)
        blocks.append(dict(frequencies=freq.tolist(),upper_weight=weight))
    assert abs(blocks[1]['upper_weight']-freq[1]**2/k**2*blocks[0]['upper_weight'])<1e-13
    mu2_readout=sum(freq**2)-2*k*k
    invariant=f*((mu2_readout/omega**2)**2-1)
    assert abs(invariant-B**2/(3*C*eps))<1.e-12
    # Grand canonical control matches mean occupancy at this background.
    curvature=-3*C*eps**2*f*(1-f)
    radial=mu2+curvature*(u-1/u)**2/(4*inertia)
    return dict(service=f,I=inertia,b2=b2,omega=omega,u=u,gap=sqrt(mu2_readout),
                invariant=invariant,perpendicular=blocks[0],parallel=blocks[1],
                fixed_speed_squared=u*u,reservoir_radial_speed_squared=1-g*g/radial,
                reservoir_mixing_speed_squared=u*u,omega_fixed_total_K=sqrt(b2*(27*27)/(3*m)**2))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--output",required=True,type=Path)
    out=p.parse_args().output
    ratio=(avail(9,5)/avail(9,9))**2
    assert ratio==511225 and 1/avail(9,5)**2==4624
    res=dict(counts={m:enumerate_slots(m) for m in (3,6,9)},M9_pair_ratio=int(ratio),
             ratio_6_to_5_one_side=str(avail(9,6)/avail(9,5)),
             exchange={m:exchange(m) for m in (3,6,9)},transfer=transfer(),
             bulk={m:poles(m) for m in [3,6,9,10,11,12,13,14]})
    out.write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
