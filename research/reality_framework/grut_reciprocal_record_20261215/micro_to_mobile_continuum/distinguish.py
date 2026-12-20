"""Additional controls. Compare a dissipative redistribution law and a nonlinear finite pulse."""
from pathlib import Path
import json,sys,math
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from network import Graph
from dynamics import Live

def series(K,M,T,n,p0,diffusive):
    # Same equilibrium and same imposed sample. Compare an overdamped current with
    # one service unit of relaxation time instead of the canonical phase.
    q=np.zeros_like(p0);p=p0
    v=[np.zeros(n) for _ in range(3)]
    for j in range(1,43):
        u=K@q
        q=M@p/j;p=-u/j
        if diffusive:
            q[-n:]=-(T@u[-n:])/j;p[-n:]=0.
        for t,a in zip([.125,.25,1.],v):a+=q[-n:]*(t**j)
        if j==4 and diffusive or j==5 and not diffusive:
            assert np.linalg.norm(q[-n:])>0.
        if j<(4 if diffusive else 5):assert np.linalg.norm(q[-n:])==0.
    assert np.linalg.norm(q[-n:])<1e-20
    return np.array([np.linalg.norm(a) for a in v])

def one(job):
    folder,c,axis,phase=job
    g=Graph(folder,c["seed"]);n=g.n;e=g.e
    t=g.tangent(c["stock"],c["static"]["b"])
    K,M=t.matrices(True)
    p=np.zeros(M.shape[0]);p[:e]=g.impulse(1.,axis,phase)
    p/=np.linalg.norm(p)
    u=series(K,M,t.T,n,p,False)
    v=series(K,M,t.T,n,p,True)
    d=Live(t);eps=.1
    def actual(sign):
        y=d.state.copy();y[e:2*e]=sign*eps*p[:e]
        dt=1./32
        for j in range(32):
            a=d.rhs(y);b=d.rhs(y+.5*dt*a);r=d.rhs(y+.5*dt*b);l=d.rhs(y+dt*r)
            y+=dt/6*(a+2*b+2*r+l)
        return d.split(y)[-2]
    direct=np.linalg.norm(actual(1)-actual(-1))/(2*eps)
    assert abs(direct/u[-1]-1)<.001
    return dict(n=n,axis=axis,coherent=u,overdamped=v,direct=direct,impulse_energy=p@(M@p)/2)

def rms(x):return np.sqrt(np.mean(np.square(x),axis=0))

if __name__=="__main__":
    w=Path(sys.argv[1])
    jobs=[(w,c,i,ph) for c in json.loads((w/'calibration.json').read_text()).values()
           for i in (1,2) for ph in [0.,np.pi/2]]
    with ProcessPoolExecutor(4) as pool:values=list(pool.map(one,jobs))
    out={}
    for n in (4096,32768):
        rows=[v for v in values if v["n"]==n]
        d={}
        for mode in ["coherent","overdamped"]:
            results={}
            for i in [1,2]:
                y=rms([r[mode] for r in rows if r["axis"]==i])
                results[i]=dict(early_ratio=y[1]/y[0],density=y.tolist())
            d[mode]=dict(readings=results,at_one_ratio=results[1]['density'][-1]/results[2]['density'][-1])
        def quotient(f):
            return rms([f(r) for r in rows if r["axis"]==1])/rms([f(r) for r in rows if r["axis"]==2])
        d['nonlinear_ratio']=quotient(lambda r:r["direct"])
        d['nonlinear_worst_relative_difference']=max(abs(r["direct"]/r["coherent"][-1]-1) for r in rows)
        d['equal_energy_linear_ratio']=quotient(lambda r:r["coherent"][-1]/math.sqrt(r["impulse_energy"]))
        out[n]=d;print(n,d,flush=True)
    (w/"distinguish.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
