"""Optimistic, post hoc fit of an arbitrary amplitude and clock to the last current map."""
from common import *
from fronts import bell
from concurrent.futures import ProcessPoolExecutor

def one(job):
    w,d=job;idx=d['index'];root=w/'return_runs'/str(idx)
    g=read(root,d['n'],'repair')
    target=np.fromfile(root/'wave',dtype='float64').reshape(12,g.n)[-1]
    # Check the file is the final, finest moving-grid signal.
    p=bell(g.pos);x=(g.deg/6)*(54/(60-g.deg))**2
    sq=np.sqrt(x);H=D(sq)@g.L@D(sq)
    assert min(x)>0 and max(x)<=1
    v0=sq*(g.L@p)
    n=160;P=np.empty((g.n,n))
    a=v0;b=H@a/6-a
    P[:,0]=a/sq;P[:,1]=b/sq
    for j in range(2,n):
        a,b=b,(H@b)/3-2*b-a
        P[:,j]=b/sq
    angles=np.pi*(np.arange(n)+.5)/n
    om=np.sqrt(6+6*np.cos(angles))
    C=2*np.cos(angles[:,None]*np.arange(n))/n;C[:,0]*=.5
    gram=P.T@P;nz=np.linalg.norm(target);products=P.T@target
    times=np.arange(24*512+1)/512
    V=np.cos(times[:,None]*om)@C
    power=np.sum((V@gram)*V,axis=1);inner=V@products
    assert power.min()>0
    residual=np.sqrt(np.maximum(0,1-inner**2/(nz**2*power)))
    at=np.argmin(residual)
    fitted=inner[at]/power[at]
    derivative=math.sqrt(v0@(H@v0))/min(sq)
    slack=derivative/(1024*np.sqrt(power.min()))
    orig=np.linalg.norm(P@V[12*512]-target)/nz
    crossing=json.loads((w/'crossing.json').read_text())
    z=next(z for z in crossing if z['index']==idx)['scores'][-1]
    from transfer import step
    v=p*0;op=D(x)@g.L
    for _ in range(24):p,v=step(op,p,v,.5)
    assert np.linalg.norm(g.L@p-P@V[12*512])<1.e-10
    # Reconstruct the independent EM comparator at s=12 to check file identity.
    from stored import gauge
    y,_=gauge(g)
    assert abs(np.linalg.norm(y[-1]-target)/nz-z['final'])<1.e-10
    check=np.linalg.norm(fitted*(P@V[at])-target)/nz
    assert abs(check-residual[at])<1.e-11
    res=dict(index=idx,best_age=times[at],best_factor=fitted,residual=check,
        derivative_bound=derivative,min_grid_norm=np.sqrt(power.min()),grid_allowance=slack,
        conservative_residual=check-slack,original_carrier=orig,
        original_gauge=z['final'],age12_free_amplitude=residual[12*512])
    print(res,flush=True)
    return res
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    with ProcessPoolExecutor(4) as pool:
        dump(w/'retime.json',list(pool.map(one,[(w,d) for d in json.loads((w/'phase_run.json').read_text())])))
