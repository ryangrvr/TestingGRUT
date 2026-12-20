"""Blind calibration. Reads only the graph and the zero / weak field Hamiltonian."""
import numpy as np
import json,sys,math
from pathlib import Path
from network import Graph,solve
from prediction import targets

def acquire(g):
    nu=10/9
    # Uniform vacuum record impulse. This Krylov subspace closes in one step.
    _,_,K,_,_=g.record(nu,0.,np.zeros(g.n))
    x=np.ones(g.n);y=K@x/nu;freq=math.sqrt(np.mean(y))
    assert max(abs(y-freq**2*x))<1.e-12
    # Check with a sampled velocity-Verlet ringdown projected on the invariant mode.
    dt=.002;v=1.;r=0.;z=[]
    for step in range(7000):
        v-=.5*dt*freq**2*r
        old=r;r+=dt*v
        v-=.5*dt*freq**2*r
        if old*r<0:z.append((step+old/(old-r))*dt)
    measured=math.pi/np.mean(np.diff(z))
    assert abs(freq-measured)<1.e-6
    static=g.static(nu)
    H,T=g.hop(nu)
    ones=np.ones(g.n);dc=solve(H,ones)
    stiffness=1/np.mean(dc)
    neutral=[]
    # A weak static potential prepares a conserved, zero-total density ripple.
    # After release, use the initial curvature of the same density reading.
    for k in [.125,.25,.5,1.]:
        m0=m1=m2=0.
        for phase in [0.,math.pi/2]:
            p=np.cos(k*g.X+phase)
            p-=dc@p/sum(dc)
            rho=solve(H,p)
            assert abs(sum(rho))<1e-6
            a=T@p
            m0+=p@rho;m1+=p@a;m2+=a@(H@a)
        w2=m1/m0
        neutral.append(dict(k=k,speed=np.sqrt(w2)/k,mean_squared_frequency=w2,
                        relative_squared_width=np.sqrt(max(0.,m2/m0-w2**2))/w2,
                        phase_impulse_speed=np.sqrt(m2/m1)/k))
    # Dynamic and equilibrium compressions differ from the uniform curvature on an irregular graph.
    out=dict(n=g.n,e=g.e,seed=g.seed,stock=nu,native_number_moves=0,
             gap=freq,ringdown=measured,static=static,uniform_stiffness=ones@(H@ones)/g.n,
             inverse_static_susceptibility=stiffness,neutral=neutral)
    out["targets"]=targets(nu,freq,static["b"],stiffness,neutral[1]["speed"])
    return out

if __name__=="__main__":
    w=Path(sys.argv[1])
    d=json.loads((w/"audit.json").read_text())
    cal={n:acquire(Graph(w,seed)) for n,seed in d["selected"].items()}
    (w/"calibration.json").write_text(json.dumps(cal,indent=2,allow_nan=False)+"\n")
