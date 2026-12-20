"""First-witness mechanical construction along the exact stationary carrier solution."""
from common import *
from support import prep
from ballot import P
from transfer import step
from fronts import bell
from concurrent.futures import ProcessPoolExecutor

def connect(g):
    p=make_table(g)
    rng=np.random.default_rng(int(g.seed)+903117)
    tape=(rng.random((g.n,3,8,18))<P).sum(axis=-1)
    passed=tape>=5
    rank=np.where(passed.any(axis=2),np.argmax(passed,axis=2)+1,0)
    pending=np.zeros_like(rank,bool)
    launches=[];events=[];inspected=0;now=0;edges=[];sizes=[]
    studied=np.zeros_like(pending)
    while True:
        # Event queue solves the first-witness schedule. Only already completed
        # routes are inspected. No distance to the boundary enters the decision.
        i,a=np.where((p[:,::2]<0)&~studied);d=2*a
        dest=np.full(len(i),-1)
        for h in range(6):
            ids=np.flatnonzero(a!=h//2)
            u=p[i[ids],h];inspected+=len(u)
            ids=ids[u>=0];u=u[u>=0]
            v=p[u,d[ids]];inspected+=len(v)
            ids=ids[v>=0];v=v[v>=0]
            b=p[v,h^1];inspected+=len(b)
            ids=ids[b>=0];b=b[b>=0]
            assert np.all((dest[ids]==-1)|(dest[ids]==b))
            dest[ids]=b
        idx=np.where(dest>=0)[0]
        studied[i[idx],a[idx]]=True
        r=rank[i[idx],a[idx]]
        for j,k in zip(idx,r):
            if k==0:continue
            u,v=i[j],dest[j];dur=3*k+2
            events.append((now+dur,u,a[j],v,tape[u,a[j],k-1]))
            launches.append((now,dur))
            assert not pending[u,a[j]];pending[u,a[j]]=True
        if not events:break
        now=min(e[0] for e in events)
        due=[e for e in events if e[0]==now];events=[e for e in events if e[0]!=now]
        sizes.append(len(due))
        for _,u,a,v,m in sorted(due):
            d=2*a
            assert p[u,d]==p[v,d+1]==-1
            p[u,d]=v;p[v,d+1]=u;edges.append((u,d,v,m))
    start,duration=np.array(launches).T
    largest=0.;debit=0.;travel=0.
    # Integrate the exact free ramp across every integer and half-integer time.
    # All original raw links already have 1/2 unit of retained energy each.
    for t in np.arange(0,now+.5,.5):
        y=np.maximum(0,t-start);mass=duration**2/4
        mom=np.minimum(duration,y)*.5
        x=(np.minimum(duration,y)/duration)**2+np.maximum(y-duration,0)*2/duration
        b=g.e+np.minimum(x,1).sum()
        q=30*g.n-b
        kinetic=.5*g.e+(.5*mom**2/mass).sum()
        largest=max(largest,abs(q+.5*b+kinetic-30*g.n))
        debit=max(debit,abs(q+b-30*g.n));travel=max(travel,x.max())
    connect.info=dict(finish=now,candidates=studied.sum(),unqualified=studied.sum()-len(edges),
        delay_counts={str(k):int((duration==k).sum()) for k in np.unique(duration)},
        stock_error=debit,energy_error=largest,max_coordinate=travel,
        signature=hashlib.sha256(np.array(edges,dtype='<i8').tobytes()).hexdigest())
    return edges,sizes,inspected

def chemistry(g):
    A=D(g.deg)-g.L;R={}
    for variable in [False,True]:
        cap=(60-g.deg) if variable else np.full(g.n,54.)
        q=30-g.deg/2;f=q/cap;s=np.sqrt(f*(1-f))
        for sym in [False,True]:
            mu=((0 if sym else g.deg)-(1-2*f)*(A@s)/s)/cap
            R['ports%d_sym%d'%(variable,sym)]=dict(rms=np.std(mu),range=np.ptp(mu))
    return R

def transfer(g):
    # tau = 1/1458, c^2 = 3 tau. Q is the Hessian with respect to q/27.
    W=D((.5*g.deg/3)*(54/(60-g.deg))**2)@g.L
    V=(g.C.T@g.C).tocsr()
    p=bell(g.pos);dp=p*0
    e=g.C.T@(np.eye(3)[g.normal]*p[g.base,None]);de=e*0
    assert np.max(abs(g.G.T@e))<1.e-11
    def trace(z):
        return .5*np.bincount(g.base,(g.C@z)[np.arange(g.f),g.normal],minlength=g.n)
    def compute(dt):
        a=[];b=[];c=[]
        phase=p;v=dp;E=e;u=de
        for t in range(1,13):
            for _ in range(round(1/dt)):
                phase,v=step(W,phase,v,dt);E,u=step(V,E,u,dt)
            a.append(g.L@phase);b.append(trace(E));c.append(trace(E)-t*trace(-V@u)/960)
        return np.array([a,b,c])
    coarse=compute(1.);fine=compute(.5);a,b,c=fine
    def err(u):return np.linalg.norm(a-u)/np.linalg.norm(a)
    return dict(error=err(b),previous=err(c),change=np.linalg.norm(coarse-fine)/np.linalg.norm(fine),
        times=np.linalg.norm(a-b,axis=1)/np.linalg.norm(a,axis=1))

def trial(job):
    folder,i=job;w=folder/str(i)
    d=json.loads((w/'result.json').read_text())
    d['passed']=False
    if not d['ready']:return d
    n=d['n']
    a=prep(w,n,connect);g=read(w,n,'repair')
    d.update(repair=a,clock=connect.info,geometry=stats(g.i,g.j,n),extra=len(g.flux)-g.f,
        degree=np.bincount(g.deg.astype(int)),chemistry=chemistry(g),free_stock=30*n-g.e,
        kinetic=.5*g.e,hop=.5*g.e)
    if d['extra']==0:d['wave']=transfer(g)
    d['passed']=bool(d['geometry']['d21']>0 and not d['extra'] and d['clock']['energy_error']<1.e-8
        and d['clock']['stock_error']<1.e-8 and d['wave']['error']<.1)
    print(i,d['geometry'],d['clock'],d.get('wave',{}).get('error'),d['passed'],flush=True)
    return d

if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    with ProcessPoolExecutor(4) as pool:
        dump(w/'symmetry.json',list(pool.map(trial,[(w/'new',i) for i in range(142,146)])))
