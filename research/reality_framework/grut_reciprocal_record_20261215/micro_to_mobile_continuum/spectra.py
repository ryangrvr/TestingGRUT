"""Cycle-space pulses. Krylov quadrature of the true finite harmonic response."""
import json,sys,math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.stats import wasserstein_distance
from concurrent.futures import ProcessPoolExecutor
from network import Graph

def krylov(K,M,p,steps):
    """KM is self-adjoint in the M seminorm. Dynamically null vectors drop out."""
    a=[];b=[];q=M@p
    norm=p@q
    x=p/math.sqrt(norm);y=q/math.sqrt(norm)
    old=np.zeros_like(x)
    for _ in range(steps):
        z=K@y
        diag=y@z
        a.append(diag)
        z-=diag*x
        if b:z-=b[-1]*old
        w=M@z
        sq=w@z
        if sq<1.e-26:break
        beta=math.sqrt(sq);b.append(beta)
        old,x=x,z/beta
        y=w/beta
    return norm,np.array(a),np.array(b)

def measure(rows,steps):
    xs=[];ws=[]
    for norm,a,b in rows:
        m=min(steps,len(a))
        v,U=eigh_tridiagonal(a[:m],b[:m-1],lapack_driver="stev" if m<6 else "stemr")
        xs.append(v);ws.append(norm*U[0]**2)
    x=np.concatenate(xs);w=np.concatenate(ws)
    w=w/sum(w)
    return x,w

def score(values,t):
    v,w=values
    line=np.array(t["frequencies"]);expected=np.array(t["weights"])
    neg=float(sum(w[v< -1.e-10]))
    # Distances on stable spectral mass, with the negative mass separately disqualifying.
    good=v>=-1.e-10
    x=np.sqrt(np.maximum(v[good],0.))
    weights=w[good]/sum(w[good])
    dist=np.abs(x[:,None]-line)
    overlap=min(np.diff(line))<.1
    near=np.argmin(dist,axis=1)
    resid=np.bincount(near,weights=weights,minlength=len(line))
    mass=float(weights[np.min(dist,axis=1)<=.05].sum())
    ot=wasserstein_distance(x,line,weights,expected)
    err=sum(abs(resid-expected))
    return dict(negative_mass=neg,minimum_ritz=float(min(v)),in_windows=mass,overlap=bool(overlap),
                nearest_bin_weights=resid.tolist(),W1=ot,residue_L1=err,
                passed=bool(neg<=1e-8 and mass>=.95 and ot<.05 and err<.1),
                within_each=[float(sum(weights[d<=.05])) for d in dist.T])

def solve(job):
    folder,cal,pol,mobile,steps=job
    g=Graph(folder,cal['seed']);n=g.n
    tangent=g.tangent(cal["stock"],cal['static']['b'])
    K,M=tangent.matrices(mobile)
    key=("mixed" if mobile else "radial") if pol==1 else "orthogonal"
    target=cal["targets"][key]
    inputs=[];norms=[];gauss=[];coupling=[]
    for angle in [0.,np.pi/2]:
        p=np.zeros(K.shape[0])
        p[:g.e]=g.impulse(cal["gap"],pol,angle)
        gauss.append(float(max(abs(g.G.T@p[:g.e]))))
        p/=np.linalg.norm(p)
        # First nonzero density coefficient from the gauge impulse, before the factor t^5/5!.
        z=M@(K@(M@(K@(M@p))))
        coupling.append(float(np.linalg.norm(z[-n:])))
        row=krylov(K,M,p,steps)
        inputs.append(row)
        norms.append(dict(mass=row[0],diag=row[1][:5].tolist(),next_beta=row[2][:5].tolist()))
    scores={s:score(measure(inputs,s),target) for s in [steps//4,steps//2,steps]}
    x,w=measure(inputs,steps)
    hist=np.histogram(np.sqrt(np.maximum(x,0.)),np.arange(0,6.0001,.025),weights=w)[0]
    # ||prod(H-omega_j^2) kick||^2, fixed by low moments; positive rules out exact support.
    exact=np.prod(x[:,None]-np.square(target["frequencies"]),axis=1)
    defect=math.sqrt(w@(exact**2))
    spectral=dict(n=n,key=key,mobile=mobile,pol=pol,probe_charge_max=max(gauss),
                  fifth_derivative_density=coupling,background=tangent.audit,
                  raw_recurrence=norms,polynomial_residual=defect,scores=scores,
                  histogram_0025=hist.round(10).tolist())
    return spectral

def main():
    folder=Path(sys.argv[1]);cal=json.loads((folder/"calibration.json").read_text())
    jobs=[(folder,c,p,m,768) for c in cal.values() for p in [1,2] for m in [False,True]]
    with ProcessPoolExecutor(4) as pool:
        rows=[]
        for d in pool.map(solve,jobs):
            print(d['n'],d['key'],d['mobile'],d['scores'][768],flush=True)
            rows.append(d)
    (folder/"spectra.json").write_text(json.dumps(rows,indent=1,allow_nan=False)+"\n")
if __name__=="__main__":main()
