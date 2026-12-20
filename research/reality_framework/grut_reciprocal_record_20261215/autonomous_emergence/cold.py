"""Conditional waves at the fixed-number minimum of the paid, fully closed support."""
from equilibrium import *
from fronts import bell, caps, first, line, inputs, CS, CHI
from transfer import step
from concurrent.futures import ProcessPoolExecutor

def fronts(g,x,p,K,M,c,energy,last=20):
    p=p/np.sqrt((p*(M@p)).sum(axis=0)*p.shape[1])
    radii=np.arange(5,15);cap=caps(x,radii);dist2=np.sum(x*x,axis=1)
    t=np.linspace(0,last,last*10+1)
    ans={}
    for steps in [2,4]:
        dt=.1/(c*steps);A=K*(dt*.5);B=M*dt
        q=np.zeros_like(p);v=p.copy()
        e=[];u=[];r=[]
        for j in range(len(t)):
            if j:
                for _ in range(steps):
                    v-=A@q;q+=B@v;v-=A@q
            den=energy(q,v)
            assert den.min()>-1.e-11
            e.append(den.sum())
            u.append((cap@den).reshape(6,-1)[:,::-1].cumsum(axis=1)[:,::-1])
            r.append(math.sqrt(dist2@den/e[-1]))
        assert abs(e[0]-1)<1.e-11 and np.max(u[0])<1.e-10
        u=np.array(u)-u[0];r=np.array(r);mask=(t>=3)&(t<=12)
        a=line(t[mask],r[mask]);b=line(np.sqrt(t[mask]),r[mask])
        ans[str(steps)]=dict(max_drift=np.max(abs(np.array(e)-1)),linear=a,sqrt=b,
            at01=first(t,u,.01,radii,c),at001=first(t,u,.001,radii,c),
            at01_by20=first(t[:201],u[:201],.01,radii,c)['complete'])
    return ans

def waves(g,f,fs):
    s=np.sqrt(f*(1-f));x=(1-2*f)/s
    K,T,tau=density(g,f)
    tau0=2*fs*(1-fs)/729;speed=math.sqrt(3*tau0)
    correction=(1-2*fs)**2/(48*fs*(1-fs))
    V=(g.C.T@g.C).tocsr()
    # Compact central input. A single Laplacian phase readout becomes weighted
    # current divergence away from the uniform limit.
    def transfer(c,h):
        W=K@T/c**2
        p=bell(g.pos);dp=np.zeros_like(p)
        E=g.C.T@(np.eye(3)[g.normal]*p[g.base,None]);dE=E*0
        assert np.max(abs(g.G.T@E))<1.e-12
        def trace(z):
            return .5*np.bincount(g.base,(g.C@z)[np.arange(g.f),g.normal],minlength=g.n)
        out=[]
        for t in range(1,13):
            for _ in range(round(1/h)):
                E,dE=step(V,E,dE,h);p,dp=step(W,p,dp,h)
            d=trace(E);jerk=t*trace(-V@dE)
            out.append([T@p/tau0,d-correction*jerk,d-jerk/960,d,d+correction*jerk])
        return np.array(out)
    def err(rows):
        return {k:np.linalg.norm(rows[:,0]-rows[:,j+1])/np.linalg.norm(rows[:,0])
                for j,k in enumerate(['chemical','previous','bare','opposite'])}
    z=transfer(speed,.5);base=err(z)
    if g.n==32768:base['refine']=np.linalg.norm(transfer(speed,.25)-z)/np.linalg.norm(z)
    base.update(outer=err(z[:,:,np.sum(g.pos**2,axis=1)>=25]),old_clock=err(transfer(CS,.5)))
    # Distribute the exact two-end Hessian to the edge midpoint.
    i,j=g.i,g.j;xe=(g.pos[i]+g.pos[j])*.5;init=bell(g.pos)[:,None]
    aa=s[j]/(8*s[i]**3);bb=s[i]/(8*s[j]**3);ab=x[i]*x[j]/4
    def carrier(q,p):
        a=q[i,0];b=q[j,0]
        return aa*a*a+bb*b*b-ab*a*b+tau*(g.G@p[:,0])**2
    nu=2*f;edge=f[i]+f[j]
    def record(q,p):
        return np.r_[nu*q[:,0]**2+p[:,0]**2/nu,edge*(g.G@q[:,0])**2]
    rec=D(nu)+g.G.T@D(edge)@g.G
    # The independently normalized scalar/record pulse is massive.
    m=fronts(g,*inputs(g,'em'))
    b=fronts(g,xe,init,K,T,speed,carrier)
    r=fronts(g,np.vstack([g.pos,xe]),init,rec.tocsr(),D(1/nu),1.,record,last=32)
    ratios={k:{name:(None if any(v['4'][k]['mean'] is None for v in (u,m)) else u['4'][k]['mean']/m['4'][k]['mean']) for name,u in [('carrier',b),('record',r)]}
        for k in ('at01','at001')}
    return dict(speed=speed,coefficient=correction,transfer=base,
        ratios=ratios,carrier=b,em=m,record=r)

def run(job):
    path,i=job;g,d,_=load(path,i)
    f,r,fs,info=filling(g)
    result=dict(index=i,profile=info)
    if i<140:
        z=waves(g,f,fs);result.update(z)
        print(i,z['transfer'],z['ratios'],flush=True)
    return result
if __name__=='__main__':
    path,out=map(Path,sys.argv[1:])
    with ProcessPoolExecutor(4) as pool:
        dump(out/'cold.json',list(pool.map(run,[(path,i) for i in range(136,142)])))
