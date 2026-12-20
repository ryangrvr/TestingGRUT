"""Prediction of a short interior signal on new histories. No mode selection."""
from support import *
from fronts import CHI,TAU
from ballot import new_stream,reballot,compile_all
from concurrent.futures import ProcessPoolExecutor

k=math.pi/4
h=2*math.sin(k/2)
def forecast(B):
    u=1/math.sqrt(1+B**2/NU)
    a=h*math.sqrt(1/u-u);b=h*math.sqrt(TAU)*(u-1/u)/(2*math.sqrt(NU))
    H=np.array([[h*h,a,0.],[a,h*h+1/u,b],[0.,b,TAU*h*h*(3+CHI*h*h)]])
    result={}
    for label in ('y0','y1','z0','z1'):
        val,vec=np.linalg.eigh(H if label=='y1' else H[:2,:2])
        weights=vec[0]**2
        if label[0]=='z':weights*=val/h**2
        assert abs(weights.sum()-1)<1e-12
        o=np.sqrt(val)
        result[label]=dict(weights=weights,omega=o,
            trace=np.cos(np.arange(1,13)[:,None]*o)@weights)
    return result,a**4*b*b

def pulse(g,pol):
    mask=g.normal==(3-pol)
    wave=mask*(1 if pol==2 else -1)*np.sin(k*(g.X[g.base]+.5))/h
    return g.C[:g.f].T@wave

def determinant(m):
    return np.linalg.det(m[np.add.outer(np.arange(3),np.arange(3))])

def evolve(g,t,live,substeps):
    ids=[np.flatnonzero((g.i==0)&(g.axis==pol))[0] for pol in (1,2)]
    K,M=t.matrices(live)
    n=K.shape[0];p=np.zeros((n,2));p[:g.e]=np.stack([pulse(g,d) for d in (1,2)],axis=1)
    def r(z):return (M@z)[ids,[0,1]]
    div0=np.max(abs(g.G.T@p[:g.e]))
    norm=r(p);assert min(abs(norm))>.1
    m=[];x=p
    for _ in range(5):
        m.append(r(x)/norm)
        x=K@(M@x)
    m=np.asarray(m).T
    # Propagate p'' = -KM p. Exact initial derivative is zero.
    # Recurrence p(t+dt)+p(t-dt)=2 cos(dt sqrt(KM)) p(t).
    # Evaluate through order 22. Both polarizations travel in the same matrices.
    old=None;series=[];dt=1/substeps
    for i in range(12*substeps):
        z=p;new=p.copy()
        for j in range(1,12):
            z=(-dt*dt/(2*j*(2*j-1)))*(K@(M@z));new+=z
        if old is not None:new=2*new-old
        old,p=p,new
        if (i+1)%substeps==0:series.append(r(p)/norm)
    div=np.max(abs(g.G.T@p[:g.e]))
    assert max(div,div0)<1e-9
    return {name+str(int(live)):dict(trace=x,moments=y,det=determinant(y),norm=norm[i],
        max_endpoint_div=max(div,div0)) for i,(name,x,y) in enumerate(zip('yz',np.array(series).T,m))}

def analyze(actual,pred,det):
    a={k:z['trace'] for k,z in actual.items()}
    p={k:z['trace'] for k,z in pred.items()}
    def score(s):
        def norm(x):return np.linalg.norm(x[s])
        delta=p['y1']-p['y0'];den=norm(delta)
        err=norm((a['y1']-a['y0'])-delta)/den
        leakage=norm(a['z1']-a['z0'])/den
        raw={k:norm(v-p[k])/norm(p[k]) for k,v in a.items()}
        return dict(delta=err,leakage=leakage,raw=raw,radial_norm=den,
                    passed=bool(err<.10 and leakage<.10 and max(raw.values())<.05))
    ratio={k:r['det']/det for k,r in actual.items()}
    return dict(early=score(slice(0,6)),late=score(slice(6,12)),relative_det=ratio,
        paired_det=ratio['y1']-ratio['y0'],null_pass=bool(all(abs(y-int(k=='y1'))<.1 for k,y in ratio.items())))

def trial(job):
    case,idx=job
    w=case/str(idx);w.mkdir(exist_ok=True)
    run=new_stream(w,case/'build',idx)
    if not run['ready']:return run
    r=reballot(w)
    run['transfer']=r
    g=read(w/'vote',32768,'repair')
    if any(sum((g.i==0)&(g.axis==j))!=1 for j in (1,2)):
        return dict(**run,missing=True)
    B=g.static(NU)['b']
    pred,det=forecast(B)
    t=g.tangent(NU,B)
    actual={};refine=0.
    for live in (False,True):
        d=evolve(g,t,live,2)
        if idx==128:
            fine=evolve(g,t,live,4)
            refine=max(refine,max(np.max(abs(d[k]['trace']-v['trace'])) for k,v in fine.items()))
            assert refine<1.e-9
        actual.update(d)
    counts=analyze(actual,pred,det)
    print(idx,r['corrected'],r['closest'],counts['early']['delta'],counts['early']['leakage'],
          counts['early']['passed'],counts['null_pass'],flush=True)
    return dict(**run,B=B,expected=pred,expected_det=det,slow_period=2*np.pi/pred['y1']['omega'][0],
                measured=actual,**counts,half_step=refine if idx==128 else None)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();case=w/'later';case.mkdir(exist_ok=True)
    build=case/'build';build.mkdir(exist_ok=True);compile_all(build)
    with ProcessPoolExecutor(4) as pool:
        trials=list(pool.map(trial,[(case,i) for i in range(128,136)]))
    counts=dict(growth=sum(z.get('old_pass',False) for z in trials),
        transfer=sum(z.get('transfer',{}).get('corrected',1.)<.10 for z in trials),
        early=sum(z.get('early',{}).get('passed',False) for z in trials),
        null=sum(z.get('null_pass',False) for z in trials),
        late=sum(z.get('late',{}).get('passed',False) for z in trials))
    print(counts,flush=True)
    dump(w/'local.json',dict(counts=counts,required=7,trials=trials))
