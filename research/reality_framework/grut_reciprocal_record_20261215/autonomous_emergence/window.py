"""Short interior experiment paired with a same-aperture ordered medium."""
from equilibrium import *
from aperture import k,times,forecast,exact
from spectra import krylov,measure,score
from concurrent.futures import ProcessPoolExecutor
import gc

def source(g,L):
    depth_v=depth(g.i,g.j,g.n)
    a=np.sin(.5*math.pi*np.clip((depth_v[g.base]-22)/6,0,1))**2
    wave=a*np.sin(k*(g.X[g.base]+.5))
    p=g.C.T@np.stack([-wave*(g.normal==2),wave*(g.normal==1)],axis=1)
    use=np.flatnonzero(np.any(p!=0,axis=1))
    dep=np.minimum(depth_v[g.i[use]],depth_v[g.j[use]])
    assert min(dep)>=21 and np.max(abs(g.G.T@p))<1.e-11
    points=g.pos[g.i[use]]
    spread=np.ptp(points,axis=0)
    cube=np.zeros((L,L,L,3,2))
    loc=tuple((points%L).T)+(g.axis[use],)
    cube[loc]=p[use]
    assert max(spread)<L-24 and np.isclose(np.linalg.norm(cube),np.linalg.norm(p))
    return p,cube,dict(min_depth=dep.min(),edges=len(use),span=spread,period=L)

def moments(K,M,p,n):
    norm=p@(M@p);m=[];den=[]
    a=p
    for j in range(12):
        y=M@a;m.append(p@y/norm)
        if j>=2:den.append(y[-n:])
        a=K@y
    return np.array(m),np.asarray(den)

def timing(t,g,p,z,clamp,live):
    a=clamp[0];b,den=live
    diff=b-a
    y=t.J.T@(t.Qr@(t.F.T@(t.DB@p[:g.e])))
    formula=y@(t.T@y)/z
    assert np.max(abs(diff[:4]))<1.e-11 and abs(formula-diff[4])<1.e-10
    assert np.max(abs(t.T@y-den[0]))<1.e-11
    def delta(h):
        return sum(diff[j]*(-1)**j*h**(2*j)/math.factorial(2*j) for j in range(4,len(b)))
    def forward(h):
        return np.linalg.norm(sum(x*(-1)**j*h**(2*j+1)/math.factorial(2*j+1)
                                      for j,x in enumerate(den,2)))
    ts=np.array([.0625,.125,.25])
    ds=[delta(x) for x in ts];fs=[forward(x) for x in ts]
    return dict(t=ts,moments0=a[:5],moments1=b[:5],eighth=formula,
                residual=abs(formula-diff[4]),density_norm=fs,return_trace=ds,
                forward_ratios=np.array(fs[1:])/fs[:-1],return_ratios=np.array(ds[1:])/ds[:-1])

def run(job):
    path,i=job;g,d,b=load(path,i);L=80;B=1.
    f,r,fs,profile=filling(g,B);t=BiasedFlux(g,f,r,B)
    edges,src,domain=source(g,L)
    ans=dict(index=i,profile=profile,source=domain,certificate=t.certificate,channels={},timing={})
    saved=[]
    for live in (0,1):
        exacts=exact(fs,B,live,L,src)
        print('control',i,live,flush=True)
        K,M=t.matrices(bool(live))
        for j,name in enumerate('yz'):
            p=np.zeros(K.shape[0]);p[:g.e]=edges[:,j]
            z=p@(M@p);pred=forecast(fs,B,j+1,live)
            if live:ans['timing'][name]=timing(t,g,p,z,saved[j],moments(K,M,p,g.n))
            else:saved.append(moments(K,M,p,g.n))
            rows=[krylov(K,M,p,192)]
            def trace(m):
                v,w=measure(rows,m);assert v.min()>-1.e-9
                return np.cos(times[:,None]*np.sqrt(np.maximum(v,0)))@w
            sig=trace(192);v,w=measure(rows,192)
            sc=score((v,w),pred);sc96=score(measure(rows,96),pred)
            ref=exacts[j]
            rel=lambda x:np.linalg.norm(sig-x)/np.linalg.norm(x)
            bins=np.arange(0,7.005,.005)
            hist=np.histogram(np.sqrt(np.maximum(v,0)),bins,weights=w)[0]
            assert abs(hist.sum()-1)<1.e-9
            result=dict(ordered=pred,matched=ref,observed=sig,score=sc,score96=sc96,
                matched_error=rel(ref['trace']),plane_error=rel(pred['trace']),
                refine=np.max(abs(sig-trace(96))),below_02=w[v<.04].sum(),histogram=hist)
            ans['channels'][name+str(live)]=result
            print(i,name,live,sc['in_windows'],result['matched_error'],result['plane_error'],result['refine'],flush=True)
        del K,M;gc.collect()
    return ans

if __name__=='__main__':
    path,out=map(Path,sys.argv[1:])
    with ProcessPoolExecutor(2) as pool:
        dump(out/'window.json',list(pool.map(run,[(path,i) for i in (140,141)])))
