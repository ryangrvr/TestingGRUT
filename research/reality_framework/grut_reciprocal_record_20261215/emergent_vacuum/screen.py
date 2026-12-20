"""Compare the analytic interior estimate with numerical stationary records."""
from support import *
from scipy.sparse.csgraph import dijkstra
from concurrent.futures import ProcessPoolExecutor

def one(job):
    w,d=job;n=d['n'];i=d['index'];b=d['measurement']['B']
    g=read(w/'scaling'/str(i),n,'repair')
    assert g.f==g.C.shape[0] and np.unique(3*g.base+g.normal).size==g.f
    assert np.array_equal(g.flux,(g.normal==2).astype(float))
    r,_,res,*_=g.relax(NU,b);resid=max(abs(res))/NU
    depth=dijkstra(sp.diags(g.deg)-g.L,indices=np.where(g.deg<6)[0],
                   unweighted=True,min_only=True)
    mu=np.sqrt(1+b*b/NU);M=np.log(mu);c=np.sinh(M)/M
    z=1+c+mu/3;lam=np.log((z+np.sqrt(z*z-4*c))/(2*c))
    assert abs(3*(c*(np.exp(lam)-1)+np.exp(-lam)-1)-mu)<1e-12
    diff=r+M;bound=np.minimum(M,8*M*np.exp(-lam*np.maximum(0,depth-1)))
    assert min(diff)>-resid-1e-12
    assert max(diff-bound)<resid+1e-12
    rec=dict(index=i,n=n,b=b,mass=mu,excursion=M,rate=lam,residual=resid,max_excess=max(diff-bound))
    for cut in (12,21):
        reg=depth>=cut
        rec[cut]=dict(sites=int(reg.sum()),upper=8*M*np.exp(-lam*(cut-1)),observed=max(abs(diff[reg])))
    print(i,rec[12],rec[21],flush=True)
    return rec

if __name__=='__main__':
    w=Path(sys.argv[1])
    reports=json.loads((w/'depth.json').read_text())
    with ProcessPoolExecutor(3) as pool:
        results=list(pool.map(one,[(w,d) for d in reports]))
    dump(w/'screen.json',results)
