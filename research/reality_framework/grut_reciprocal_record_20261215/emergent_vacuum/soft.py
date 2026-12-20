"""Low spectrum of the Hodge operator. Resolve longitudinal modes explicitly."""
from support import *
from scan import vacuum
from concurrent.futures import ProcessPoolExecutor
def low(job):
    w,n,arm=job
    g=read(w,n,arm);V=vacuum(g)
    H=(V+1.25*(g.G@g.G.T)).tocsr()
    # Slightly split exact scalar / transverse coincidences using a nonunit penalty.
    a,x=eigsh(H,k=20,which='SA',tol=3e-8,v0=np.sin(np.arange(g.e)*.127),ncv=64)
    err=np.linalg.norm(H@x-x*a,axis=0)
    div=np.linalg.norm(g.G.T@x,axis=0);keep=div<1e-5
    assert max(err)<3e-6 and min(a)>0 and np.all(div[~keep]>.01)
    y=x[:,keep]
    soft=1/(g.e*(y**4).sum(axis=0))
    support=dict(hodge_omega=np.sqrt(a),physical=keep,physical_omega=np.sqrt(a[keep]),
        physical_participation=soft,below_one_percent=int(np.sum(soft<.01)),residual=max(err),
        longitudinal_count=int((~keep).sum()))
    print(n,arm,keep.sum(),np.sqrt(a[keep][0]),min(soft),max(err),flush=True)
    return support
if __name__=='__main__':
    w=Path(sys.argv[1])
    jobs=[(w,n,a) for n in (4096,32768) for a in ARMS]
    with ProcessPoolExecutor(3) as pool:
        rows=list(pool.map(low,jobs))
    dump(w/'soft.json',{str(n)+a:r for (_,n,a),r in zip(jobs,rows)})
