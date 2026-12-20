"""Count bridge obstructions. Test a compact polarization null and a dilution comparator."""
from equilibrium import *
from aperture import k
from ordered import ordered
from concurrent.futures import ProcessPoolExecutor

def inventory(root,i):
    g,d,b=load(root,i);links=[[] for _ in range(g.n)]
    for u,v in zip(g.i[:b].tolist(),g.j[:b].tolist()):
        links[u].append(v);links[v].append(u)
    leaves=sum(len(e)==1 for e in links)
    # Iterative low-link DFS. A non-tree edge cannot be a bridge.
    low=[0]*g.n;dis=[0]*g.n;parent=[-1]*g.n
    stack=[(0,iter(links[0]))];count=dis[0]=low[0]=1;bridges=0
    while stack:
        x,it=stack[-1];v=next(it,None)
        if v is None:
            stack.pop();a=parent[x]
            if a>=0:
                if low[x]>dis[a]:bridges+=1
                low[a]=min(low[a],low[x])
        elif not dis[v]:
            count+=1;dis[v]=low[v]=count;parent[v]=x
            stack.append((v,iter(links[v])))
        elif parent[x]!=v:low[x]=min(low[x],dis[v])
    assert count==g.n and bridges>=leaves
    # Both ends of each two-step path have equal parity on this chart.
    assert np.all((g.pos[g.i].sum(axis=1)-g.pos[g.j].sum(axis=1))%2)
    return dict(index=i,leaves=leaves,bridges=bridges,direct_pivots=0,
        input=d['reference'],times=d['time'],repair=d['ledger'],
        votes=sum(d['attempts']),rejected=sum(d['attempts'])-g.e+b)

def null(job):
    root,i=job
    g,_,_=load(root,i);f,r,fs,_=filling(g,1)
    t=BiasedFlux(g,f,r,1)
    z=depth(g.i,g.j,g.n)
    edge=np.minimum(z[g.i],z[g.j])
    def taper(z):return np.sin(.5*math.pi*np.clip((z-22)/6,0,1))**2
    shape=taper(edge)*(g.axis==2)*np.cos(k*g.xe)
    p=g.C.T@(g.C@shape)
    assert edge[p!=0].min()>=21 and max(abs(g.G.T@p))<1.e-10
    radial=g.C.T@(-taper(z[g.base])*(g.normal==2)*np.sin(k*(g.X[g.base]+.5)))
    def m4(p):
        y=t.J.T@(t.Qr@(t.F.T@(t.DB@p)))
        return y@(t.T@y)/(p@(t.DB@p))
    residual=np.max(abs((g.C@p)[g.normal==2]))
    assert residual<1.e-11
    return dict(index=i,div=max(abs(g.G.T@p)),curl_z=residual,radial=m4(radial),
           double=m4(p),ratio=m4(p)/m4(radial))

def pressure():
    # A fixed-unit background at the initial epoch. Infinite, completed bulk only.
    cases=[]
    for q in (1,4,7,8,9,12,18,24,27,30):
        nu=q/27;u=(1+1/nu)**(-.5)
        cases.append(dict(free=q,margin=3*u-(u-1/u)**2/(4*nu)))
    crit=brentq(lambda n:12*n**3*math.sqrt(1+1/n)-1,1.e-4,1.)
    ac=brentq(lambda a:a-12*math.sqrt(1+1/a),1,25)
    return dict(free_critical=27*crit,rows=cases,
        dilution_threshold=ac,expansion=[ordered(a,1.,1.) for a in (1,8,12,16,32)])

if __name__=='__main__':
    root,out=map(Path,sys.argv[1:])
    with ProcessPoolExecutor(2) as pool:
        x=list(pool.map(null,[(root,i) for i in (140,141)]))
    dump(out/'controls.json',dict(null=x,inventory=[inventory(root,i) for i in range(136,140)],
        pressure=pressure()))
