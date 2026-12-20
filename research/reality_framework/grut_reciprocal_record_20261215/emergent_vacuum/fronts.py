"""Two independent Hamiltonians, local inputs, positive local energy receivers."""
from support import *
from scan import vacuum,spectrum,krylov
from concurrent.futures import ProcessPoolExecutor
F=NU/2
TAU=2*F*(1-F)/27**2
CHI=(1-2*F)**2/(8*F*(1-F))
CS=math.sqrt(3*TAU)
def bell(x):
    a=(x*x).sum(axis=1)
    return np.maximum(np.exp(-a/(2*1.45**2))-np.exp(-3.75**2/(2*1.45**2)),0)

def inputs(g,kind):
    xe=.5*(g.pos[g.i]+g.pos[g.j]);C=g.C
    if kind=='em':
        W=1/(g.U@np.ones(g.n));A=abs(C)
        xf=(A@xe)/(A@np.ones(g.e))[:,None]
        x=np.vstack([xe,xf]);p=np.stack([C[:g.f].T@(bell(xf[:g.f])*(g.normal==a))
            for a in range(3)],axis=1)
        assert max(abs((g.G.T@p).ravel()))<1.e-10
        def energy(q,p):
            return np.r_[np.einsum('ij,ij->i',p,p),W*((C@q)**2).sum(axis=1)]
        return x,p,vacuum(g),sp.eye(g.e,format='csr'),1.,energy
    H,T=g.hop(NU)
    def energy(q,p):
        return np.r_[.5*g.deg*q[:,0]**2,CHI*(g.G@q[:,0])**2+TAU*(g.G@p[:,0])**2]
    return np.vstack([g.pos,xe]),bell(g.pos)[:,None],H,T,CS,energy

def caps(x,radii):
    rows=[];cols=[]
    for a in range(3):
        for direction in (1,-1):
            j=np.floor(direction*x[:,a]+1e-11).astype(int)-radii[0]
            ok=np.where(j>=0)[0]
            rows.extend((((2*a+(direction<0))*len(radii))+
                np.clip(j[ok],0,len(radii)-1)).tolist())
            cols.extend(ok.tolist())
    return csr(rows,cols,np.ones(len(rows)),(6*len(radii),len(x)))

def line(x,y):
    a,b=np.polyfit(x,y,1);sd=math.sqrt(np.mean((a*x+b-y)**2))
    return dict(slope=a,intercept=b,rmse=sd)

def first(t,h,epsilon,r,c):
    idx=h>=epsilon
    times=np.full(h.shape[1:],np.nan)
    for d,i in zip(*np.where(idx.any(axis=0))):
        j=np.argmax(idx[:,d,i]);u=h[:,d,i];assert j>0
        times[d,i]=t[j-1]+(t[j]-t[j-1])*(epsilon-u[j-1])/(u[j]-u[j-1])
    def measure(r,R):
        speeds=[]
        for y in R:
            if not np.isfinite(y).all():speeds.append(None);continue
            fit=line(r,y);assert fit['slope']>0
            speeds.append(c/fit['slope'])
        use=[z for z in speeds if z is not None]
        return dict(speeds=speeds,mean=np.mean(use) if use else None,
            spread=np.ptp(use)/np.mean(use) if len(use)>1 else None,complete=len(use))
    result=dict(times=[[z/c if math.isfinite(z) else None for z in y] for y in times],
                **measure(r,times))
    if len(r)>5:
        result.update(near=measure(r[:5],times[:,:5]),far=measure(r[5:],times[:,5:]))
    return result

def propagate(g,kind,filter_steps=0):
    x,p,K,M,c,energy=inputs(g,kind)
    # Optional polynomial preparation only. Leave evolution unchanged.
    for _ in range(filter_steps):
        p=p-(K@(M@p))/(24*c*c)
    # Spectral diagnostic only. Evolution uses the sparse original generators.
    p=p/np.sqrt((p*(M@p)).sum(axis=0)*p.shape[1])
    if kind=='carrier':
        # Factor the phase seminorm. The constant phase is exactly invisible.
        A=math.sqrt(TAU)*g.G;B=(A@K@A.T).tocsr()
        rows=[krylov(B,sp.eye(g.e,format='csr'),A@v,192) for v in p.T]
    else:rows=[krylov(K,M,v,192) for v in p.T]
    omega,b=spectrum(rows,192)
    unit=omega/c
    h0=energy(p*0,p);assert abs(h0.sum()-1)<1.e-10
    radii=np.arange(5,8 if g.n==4096 else 15)
    last=10 if g.n==4096 else 20
    cap=caps(x,radii);square=(x*x).sum(axis=1)
    t=np.linspace(0,last,10*last+1)
    def one(steps):
        y=p.copy();z=np.zeros_like(y)
        dt=.1/(c*steps)
        # Kick-drift-kick Störmer-Verlet.
        B=M*dt;A=K*(dt*.5)
        e=[];u=[];r=[]
        for i in range(len(t)):
            if i:
                for _ in range(steps):
                    y-=A@z;z+=B@y;y-=A@z
            den=energy(z,y)
            e.append(den.sum());u.append((cap@den).reshape(6,-1)[:,::-1].cumsum(axis=1)[:,::-1])
            r.append(math.sqrt(square@den/den.sum()))
        u=np.array(u)-u[0];r=np.array(r)
        ix=(t>=3)&(t<=(6 if g.n==4096 else 12))
        fit=line(t[ix],r[ix]);sq=line(np.sqrt(t[ix]),r[ix])
        return dict(max_drift=np.max(abs(np.array(e)-1)),rms=r,linear=fit,sqrt=sq,
          at01=first(t,u,.01,radii,c),at001=first(t,u,.001,radii,c),slope_units=c*fit['slope'])
    coarse=one(2);fine=one(4)
    return dict(speed_unit=c,low_mass=b[unit<1].sum(),rms_frequency=math.sqrt(b@(unit*unit)),
        radii=radii,initial_tail=(cap@h0).sum(),coarse=coarse,fine=fine)
def run(job):
    w,n,a,k=job
    result=propagate(read(w,n,a),k)
    d=result['fine'];x=d['at01'];z=d['at001']
    print(n,a,k,'c',x['complete'],x['mean'],x['spread'],z['mean'],'low',result['low_mass'],
        'fits',d['linear']['rmse'],d['sqrt']['rmse'],'drift',d['max_drift'],flush=True)
    return result
if __name__=='__main__':
    w=Path(sys.argv[1])
    jobs=[(w,n,a,k) for n in (4096,32768) for k in ('carrier','em') for a in ARMS]
    with ProcessPoolExecutor(5) as pool:
        rows=list(pool.map(run,jobs))
    dump(w/'fronts.json',{str(n)+a+k:r for (_,n,a,k),r in zip(jobs,rows)})
