"""Unscored follow-ups on 142-145 after the predeclared zero-field test."""
from equilibrium import *
from cold import fronts,inputs,bell
from window import timing,moments,k
from concurrent.futures import ProcessPoolExecutor

def magnetic(g):
    # Conserve total mobile stock. B=1 is maintained by the indicated external current.
    m=60-g.deg;a=m/54
    G=g.G;U=abs(G);A=D(g.deg)-g.L;B=1.
    load=g.U.T@(.5*g.flux**2);f=np.full(g.n,.5);r=np.zeros(g.n)
    for it in range(50):
        nu=m*f/27;edge=(U@nu)/2;d=G@r
        press=load*np.exp(r)
        force=nu*np.sinh(r)+G.T@(edge*np.sinh(d))+press
        R=D(nu*np.cosh(r)+press)+G.T@D(edge*np.cosh(d))@G
        if max(abs(force))>1.e-12:r-=solve(R,force)
        c=2*(np.cosh(r)-1)+U.T@(np.cosh(G@r)-1)
        h=A@np.sqrt(f*(1-f))
        def response(mu):
            z=(c-mu)*a
            return .5*(1-z/np.sqrt(z*z+4*h*h))
        mu=brentq(lambda x:np.sum(m*(response(x)-.5)),-10,10,xtol=5e-14)
        f=response(mu);s=np.sqrt(f*(1-f))
        err=np.max(abs(c-(1-2*f)*(A@s)/(a*s)-mu))
        nu=m*f/27;edge=U@nu/2;d=G@r
        fr=max(abs(nu*np.sinh(r)+G.T@(edge*np.sinh(d))+load*np.exp(r)))
        if max(err,fr)<1.e-10:break
    assert max(err,fr)<1.e-10 and abs(m@(f-.5))<1.e-7
    # Read out the radial and gauge blocks at physical nu. Replace both
    # carrier blocks, then recertify the actual scaled comparison matrix.
    t=BiasedFlux(g,nu/2,r,B)
    Q,t.T,_=density(g,f)
    t.Q=D(1/a)@Q@D(1/a)
    def compare(V):return D(2*V.diagonal())-abs(V)
    L=sp.bmat([[compare(t.H-D(2*load*np.exp(r))),-abs(t.J)],
            [-abs(t.J.T),compare(t.Q)]],format='csr')
    x=solve(L,np.ones(L.shape[0]))
    assert min(x)>0 and min(L@x)>0
    z=depth(g.i,g.j,g.n)
    site=z>=21
    out=dict(steps=it+1,q_core=np.mean(27*nu[site]),q_min=min(27*nu),q_max=max(27*nu),
        relative_stock=abs(m@(f-.5))/(30*g.n),chemical=err,radial=fr,bound=min(x),
        product=min(L@x),drive_rms=t.certificate['rms_drive'],div=t.certificate['div'])
    # Do not use a single-curl z source as an exact null for finite apertures.
    def taper(z):return np.sin(.5*math.pi*np.clip((z-22)/6,0,1))**2
    ed=np.minimum(z[g.i],z[g.j])
    base=taper(z[g.base])*(g.normal==2)*np.sin(k*(g.X[g.base]+.5))
    y=-g.C.T@base
    control=g.C.T@(g.C@(taper(ed)*(g.axis==2)*np.cos(k*g.xe)))
    def m4(p):
        assert ed[p!=0].min()>=21 and max(abs(G.T@p))<1.e-12
        v=t.J.T@(t.Qr@(t.F.T@(t.DB@p)))
        return v@(t.T@v)/(p@(t.DB@p))
    p=np.r_[y,np.zeros(3*g.n)]
    K,M=t.matrices(False)
    clamp=moments(K,M,p,g.n)
    K,M=t.matrices(True)
    out.update(timing=timing(t,g,p,p@(M@p),clamp,moments(K,M,p,g.n)),
               null_ratio=m4(control)/m4(y))
    return out

def arrivals(g):
    q=30-g.deg/2
    nu=q/27;v=(nu[g.i]+nu[g.j])/2
    xe=.5*(g.pos[g.i]+g.pos[g.j]);init=bell(g.pos)[:,None]
    k=.5*g.deg*(54/(60-g.deg))**2
    tau=.5/729
    def carrier(u,p):return np.r_[k*u[:,0]**2,tau*(g.G@p[:,0])**2]
    def record(u,p):return np.r_[nu*u[:,0]**2+p[:,0]**2/nu,v*(g.G@u[:,0])**2]
    X=np.vstack([g.pos,xe])
    a=fronts(g,*inputs(g,'em'))
    b=fronts(g,X,init,D(k),tau*g.L,np.sqrt(3*tau),carrier)
    c=fronts(g,X,init,(D(nu)+g.G.T@D(v)@g.G).tocsr(),D(1/nu),1.,record,32)
    return {k:{name:{s:{l:t[l] for l in ('complete','mean','spread')} for s,t in
            ((s,data[s][k]) for s in ('2','4'))} for name,data in
            [('em',a),('carrier',b),('record',c)]} for k in ['at01','at001']}

def run(job):
    w,i=job;d=json.loads((w/'result.json').read_text())
    if not d['ready']:return dict(index=i,ready=False)
    g=read(w,d['n'],'repair')
    x=magnetic(g);y=arrivals(g)
    print(i,x['timing']['forward_ratios'],x['timing']['return_ratios'],x['null_ratio'],
        [z['4']['mean'] for z in y['at01'].values()],flush=True)
    return dict(index=i,magnetic=x,fronts=y)

if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    with ProcessPoolExecutor(4) as pool:
        dump(w/'probes.json',list(pool.map(run,[(w/'new'/str(i),i) for i in range(142,146)])))
