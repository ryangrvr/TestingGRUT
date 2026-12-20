"""Prescribed finite outer growth on the archived charts. No absorbing layer."""
from inputs import *
from scipy.fft import dct

def polynomial(order,h=8):
    z=(np.arange(order)+.5)*np.pi/order
    omega=np.sqrt(16*(1+np.cos(z)))
    x=h*omega
    C=dct(np.stack([np.cos(x),np.sin(x)/omega,-np.sin(x)*omega]),axis=1)/order
    C[:,0]*=.5
    return C.T

def propagate(H,u,v,C):
    # Spectral interval [0,32] and time 8. First and second columns of
    # the Hamiltonian flow act on initial displacement and velocity.
    u0,v0=u,v
    q,p=np.zeros_like(u),np.zeros_like(v)
    for j,(a,b,c) in enumerate(C):
        q+=a*u+b*v;p+=c*u+a*v
        if j==0:u,v=H@u,H@v
        else:
            u0,u=u,2*(H@u)-u0
            v0,v=v,2*(H@v)-v0
    return q,p

def one(job):
    root,i,style,band,order=job
    g,b,_=graph(root,i);n=g.n;z=depth(g.i,g.j,n);inside=z>=12
    mask=(g.i[b:]>=0)&inside[g.i[b:]]&inside[g.j[b:]]
    sources=np.unique(g.i[b:][mask])
    loc=np.zeros(n);loc[sources]=1;ns=len(sources);k=.25
    w2=(1+4*np.sin(np.pi/8)**2 if band=='low' else 25.)
    m=(30-g.deg/2)/27
    if style=='step':m=m*np.where(z<6,.25,1.)
    if style=='taper':m=m*4**(-np.maximum(0.,1-z/12))
    sq=np.sqrt(m)
    mix=sp.csr_matrix((-k/sq[sources],(sources,np.arange(ns))),shape=(n,ns))
    c=2*m[g.i]*m[g.j]/(m[g.i]+m[g.j])
    charge=.5*(inside[g.i].astype(float)+inside[g.j].astype(float))
    u=np.zeros(n+ns);v=u.copy()
    v[n:]=np.random.default_rng(617319+i).choice([-1.,1.],size=ns)
    C=polynomial(order);E=.5*ns;work=0;rows=[];prev=0
    def energy():
        field=.5*(u[:n]**2+v[:n]**2)
        edge=.5*W*(g.G@(u[:n]/sq))**2
        group=.5*(v[n:]**2+(w2-k)*u[n:]**2+k*(u[n:]-u[sources]/sq[sources])**2)
        return field.sum()+edge.sum()+group.sum(),field[inside].sum()+charge@edge+group.sum(),group.sum()
    for a in range(28):
        level=max(0,6-a)
        if a<=6:
            W=c*((z[g.i]>=level)&(z[g.j]>=level))
            work+=.5*((W-prev)@((g.G@(u[:n]/sq))**2))
            prev=W
            R=D(1+k*loc/m)+D(1/sq)@g.G.T@D(W)@g.G@D(1/sq)
            M=sp.bmat([[R,mix],[mix.T,w2*sp.eye(ns)]],format='csr')
            H=(M/16-sp.eye(n+ns)).tocsr()
        u,v=propagate(H,u,v,C)
        total,inner,gate=energy()
        rows.append(dict(time=(a+1)*8,export=(E-inner)/E,gate=gate/E,
            growth_work=work/E,balance=(total-E-work)/E,
            rms=np.sqrt(np.mean((u[:n][z>=21]/sq[z>=21])**2))))
    return dict(index=i,style=style,band=band,order=order,emitters=ns,
            peak=max(z['export'] for z in rows),end=rows[-1]['export'],
            final_rms=max(z['rms'] for z in rows[-4:]),drift=max(abs(z['balance']) for z in rows),
            rows=rows)

if __name__=='__main__':
    root,w=map(Path,sys.argv[1:])
    jobs=[(root,i,s,f,44) for i in range(150,154) for s in ['uniform','step','taper'] for f in ['low','high']]
    jobs += [(root,150,'taper',f,56) for f in ['low','high']]
    with ProcessPoolExecutor(6) as pool:
        results=[]
        for z in pool.map(one,jobs):
            results.append(z)
            print(z['index'],z['style'],z['band'],z['end'],z['final_rms'],z['drift'],flush=True)
    dump(w/'cooling.json',results)
