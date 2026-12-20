"""Read every antinode, including missing detectors in the denominator."""
from support import *
from local import forecast,pulse
from scipy.sparse.csgraph import dijkstra
from concurrent.futures import ProcessPoolExecutor

def signal(g,t,live,ids):
    K,M=t.matrices(live)
    p=np.zeros((K.shape[0],2));p[:g.e]=np.stack([pulse(g,d) for d in (1,2)],axis=1)
    q=np.zeros_like(p)
    def readout(v):return (M@v)[ids,[0,1]]
    norm=readout(p)
    eligible=np.all(np.abs(norm)>1e-10,axis=1);norm[~eligible]=1
    z=p;m=[]
    for _ in range(5):
        m.append(readout(z)/norm)
        z=K@(M@z)
    m=np.asarray(m).transpose(1,2,0)
    det=np.linalg.det(m[:,:,np.add.outer(np.arange(3),np.arange(3))])
    tr=[]
    # Independent first-order Taylor evolution in q and p.
    for i in range(12):
        x=q;y=p
        for term in range(1,25):
            x,y=(.5/term)*(M@y),(-.5/term)*(K@x)
            q=q+x;p=p+y
        if i%2:tr.append(readout(p)/norm)
    return np.asarray(tr).transpose(1,2,0),det,eligible,m

def run(job,n=32768):
    w,index,arm,r=job
    g=read(w,n,arm)
    sites=np.where(g.X%4==0)[0]
    nxt=np.full((g.n,3),-1)
    nxt[g.i,g.axis]=np.arange(g.e)
    present=np.all(nxt[sites,1:]>=0,axis=1)
    chosen=sites[present];ids=nxt[chosen,1:]
    b=g.static(NU)['b']
    t=g.tangent(NU,b)
    pred,target=forecast(b)
    actual={};delta={};det={};keep=np.ones(len(chosen),bool)
    check=0.;moments=[]
    for live in (False,True):
        tr,d,ok,m=signal(g,t,live,ids)
        moments.append(m)
        keep&=ok
        for j,axis in enumerate('yz'):
            name=axis+str(int(live))
            actual[name]=tr[:,j];det[name]=d[:,j]
            if arm=='repair' and r is not None:
                root=np.where(chosen==0)[0][0]
                check=max(check,max(abs(actual[name][root]-r['measured'][name]['trace'][:6])))
    assert check<1e-9
    ref={k:z['trace'][:6] for k,z in pred.items()}
    want=ref['y1']-ref['y0'];den=np.linalg.norm(want)
    norm=lambda x:np.linalg.norm(x,axis=-1)
    err=norm(actual['y1']-actual['y0']-want)/den
    leak=norm(actual['z1']-actual['z0'])/den
    clean=np.maximum.reduce([norm(v-ref[k])/norm(ref[k]) for k,v in actual.items()])
    dt=np.maximum.reduce([abs(d/target-int(k=='y1')) for k,d in det.items()])
    wave=np.zeros(g.n,bool);null=np.zeros(g.n,bool);eligible=np.zeros(g.n,bool)
    eligible[chosen]=keep;wave[chosen]=(err<.10)&(leak<.10)&(clean<.05)&keep
    null[chosen]=(dt<.10)&keep
    A=sp.diags(g.deg)-g.L
    depth=dijkstra(A,indices=np.flatnonzero(g.deg<6),min_only=True,unweighted=True)
    def group(sel):
        return dict(total=len(sel),eligible=eligible[sel].sum(),wave=wave[sel].sum(),
            null=null[sel].sum(),both=(null[sel]&wave[sel]).sum())
    row=group(sites)
    if r is None:
        p=np.stack([pulse(g,d) for d in (1,2)],axis=1)
        x=t.DB@p;v=t.J.T@(t.F.T@x)/NU
        y=t.DB@(t.F@(t.J@(t.T@v)))/NU
        pred8=y[ids,[0,1]][keep]/x[ids,[0,1]][keep]
        delta=(moments[1]-moments[0])[keep]
        residual=np.max(abs(delta[:,:,4]-pred8))
        low=np.max(abs(delta[:,:,:4]))
        detdiff=(det['y1']-det['y0'])[keep]
        m=moments[0][keep,0,:]
        err=np.max(abs(detdiff-(m[:,0]*m[:,2]-m[:,1]**2)*pred8[:,0]))
        assert low<1.e-9 and residual<1.e-8 and err<1.e-7
        row.update(max_lower=low,max_eighth=residual,max_det=err,peak_eighth=np.max(abs(pred8)))
    bins={j:group(sites[depth[sites]==j]) for j in range(1+int(max(depth[sites])))}
    frac=row['both']/len(sites)
    print(index,arm,frac,row['wave']/len(sites),row['null']/len(sites),flush=True)
    return dict(index=index,arm=arm,**row,fraction=frac,by_depth=bins,origin_recheck=check,B=b)

if __name__=='__main__':
    w=Path(sys.argv[1]);rows=json.loads((w/'local.json').read_text())['trials']
    jobs=[(w/'later'/str(i)/'vote',i,'repair',r) for i,r in enumerate(rows,128)]
    jobs.append((w/'later'/'128',128,'raw',rows[0]))
    with ProcessPoolExecutor(3) as pool:
        values=list(pool.map(run,jobs))
    n=sum(x['fraction']>=.8 for x in values[:-1])
    dump(w/'coverage.json',dict(above=n,passed=n>=7,ballot=values[:-1],raw=values[-1]))
