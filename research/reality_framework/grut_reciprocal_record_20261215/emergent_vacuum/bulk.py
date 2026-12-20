"""Check local residual support and finite-size bounds without diagonalization."""
from support import *
from prepare import P
from local import pulse,h,k
from concurrent.futures import ProcessPoolExecutor

def exam(arg):
    w,r=arg;n=r['n']
    g=read(w/'scaling'/str(r['index']),n,'repair')
    assert g.C.shape[0]==g.f and g.deg.max()<=6
    bad=(g.deg<6)
    near=bad|((abs(g.G).T@(abs(g.G)@bad.astype(float)))>0)
    mask=near[g.i]|near[g.j]
    assert mask.sum()<=42*bad.sum()
    results=[]
    for pol in (1,2):
        v=(g.axis==pol)*np.cos(k*g.xe)
        z=pulse(g,pol)
        assert np.max(abs(g.G.T@z))<1e-10
        d=g.C.T@(g.C@v)-h**2*v
        assert np.max(abs(d[~mask]))<1e-11
        assert np.max(abs((z-v)[~mask]))<1e-11
        minnorm=abs(v@z)/np.linalg.norm(z)
        results.append(dict(pol=pol,residual_over_input=np.linalg.norm(d)/np.linalg.norm(v),
                  relative_projection_floor=minnorm/np.linalg.norm(v),
                  squared_frequency_rms_bound=np.linalg.norm(d)/minnorm,
                  interval10_leakage_bound=min(1.,(np.linalg.norm(d)/(.19*h*h*minnorm))**2)))
    return dict(n=n,seed=r['seed'],bad=int(bad.sum()),fraction=bad.mean(),mask_edges=int(mask.sum()),
        E=g.e,results=results)

if __name__=='__main__':
    w=Path(sys.argv[1])
    rows=json.loads((w/'depth.json').read_text())
    fail=sum(math.comb(18,q)*P**q*(1-P)**(18-q) for q in range(5))
    with ProcessPoolExecutor(2) as pool:
        data=list(pool.map(exam,[(w,r) for r in rows]))
    print([(r['n'],r['fraction'],r['results'][0]['squared_frequency_rms_bound']) for r in data])
    dump(w/'bulk.json',dict(one_failure=fail,eight_failures=fail**8,lower_fraction=fail**9/(6*(1-fail)),charts=data))
