"""Graph spectral measures of the actual archived emitter experiments. No new pilot state."""
from setup_chart import *
from concurrent.futures import ProcessPoolExecutor
import emission
import scipy.sparse as sp

def bands(H,data,mask,mass):
    # Chebyshev moments of a windowed observable and its unwindowed cross measure.
    n=len(mask)
    p=np.column_stack([v[0][:n] for v in data])/np.sqrt(mass[:,None])
    v=np.column_stack([v[1][:n] for v in data])/np.sqrt(mass[:,None])
    X=np.stack([p*mask[:,None],p,v*mask[:,None]],axis=2).reshape(n,-1)
    m=[]
    def trace(Y):
        u=Y.reshape(n,4,3)
        return np.array([(X.reshape(n,4,3)[:,:,0]*u[:,:,0]).sum(),
                         (X.reshape(n,4,3)[:,:,0]*u[:,:,1]).sum(),
                         (p*u[:,:,1]).sum(),
                         (X.reshape(n,4,3)[:,:,2]*u[:,:,2]).sum()])
    a=X;b=H@a;m=[trace(a),trace(b)]
    for _ in range(2,194):
        a,b=b,2*(H@b)-a;m.append(trace(b))
    m=np.array(m)
    # L=6(I+H). Multiplication by 1+L weights the elastic plus on-site term.
    energy=7*m[:-1,0]+3*(m[1:,0]+np.r_[m[1,0],m[:-2,0]])+m[:-1,3]
    moments=np.column_stack((m[:-1],energy))
    def calc(N):
        j=np.arange(N);a=np.pi/(N+1)
        damping=((N-j+1)*np.cos(a*j)+np.sin(a*j)/np.tan(a))/(N+1)
        def upper(lam):
            t=np.arccos((lam-6)/6)
            c=np.r_[t,2*np.sin(t*j[1:])/j[1:]]/np.pi
            return (c*damping)@moments[:N]
        hi=upper(9);mid=upper(3)-hi
        F=np.array([moments[0]-mid-hi,mid,hi]).T
        assert min(F[[0,2,3,4]].ravel())>=-1.e-10
        return F/moments[0,:,None]
    out=calc(192);coarse=calc(96)
    return dict(core_ms=m[0,0]/(4*sum(mask)),core=out[0],cross=out[1],full=out[2],
                kinetic=out[3],window_energy=out[4],coarse=coarse[0],
                average_lambda=6*(1+m[1,0]/m[0,0]),
                second_moment=36*(1.5+2*m[1,0]/m[0,0]+.5*m[2,0]/m[0,0]))

def one(job):
    v,i,style=job
    g,b,_=graph(v,i)
    z=depth(g.i,g.j,g.n)
    m=(30-g.deg/2)/27
    if style=='step':m=m*np.where(z<6,.25,1.)
    if style=='taper':m=m*4**(-np.maximum(0.,1-z/12))
    H=(g.G.T@g.G/6-sp.eye(g.n)).tocsr()
    old=json.loads((parent/'emission.json').read_text())
    rows=[]
    original=emission.propagate
    for aligned in [False,True]:
        for label in ['low','moment']:
            last=[]
            def keep(*args):
                r=original(*args)
                last.append(r)
                if len(last)>4:last.pop(0)
                return r
            emission.propagate=keep
            try:q=emission.run((v,i,style,label,aligned,44))
            finally:emission.propagate=original
            prior=next(x for x in old if x['index']==i and x['style']==style and x['band']==label and
                       x['aligned']==aligned and x['order']==44)
            assert prior==q
            f=bands(H,last,z>=21,m)
            rows.append(dict(index=i,style=style,aligned=aligned,frequency=label,**f))
    return rows
if __name__=='__main__':
    v,w=map(lambda s:Path(s).resolve(),sys.argv[1:])
    jobs=[(v,i,s) for s in ('uniform','step','taper') for i in range(150,154)]
    with ProcessPoolExecutor(3) as pool:
        dump(w/'spectrum.json',[q for r in pool.map(one,jobs) for q in r])
