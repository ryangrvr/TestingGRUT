"""Local spectral moment, controlled frequency and sign changes on the parent radiator."""
from chart_inputs import *
from cooling import D, polynomial, propagate
import scipy.sparse as sp

def run(job):
    root,i,style,band,aligned,order=job
    g,b,_=graph(root,i);n=g.n
    z=depth(g.i,g.j,n);inside=z>=12
    eligible=inside[g.i[b:]]&inside[g.j[b:]]
    sources=np.unique(g.i[b:][eligible])
    k=.25;ns=len(sources);w2=7.25 if band=='moment' else 1+4*np.sin(np.pi/8)**2
    m=(30-g.deg/2)/27
    if style=='step':m=m*np.where(z<6,.25,1.)
    if style=='taper':m=m*4**(-np.maximum(0.,1-z/12))
    sq=np.sqrt(m);loc=np.zeros(n);loc[sources]=1
    mix=sp.csr_matrix((-k/sq[sources],(sources,np.arange(ns))),shape=(n,ns))
    c=2*m[g.i]*m[g.j]/(m[g.i]+m[g.j])
    charge=.5*(inside[g.i].astype(float)+inside[g.j].astype(float))
    u=np.zeros(n+ns);v=u.copy()
    v[n:]=1. if aligned else np.random.default_rng(617319+i).choice([-1.,1.],size=ns)
    C=polynomial(order);E=.5*ns;work=0;rows=[];prev=0
    for a in range(28):
        level=max(0,6-a)
        if a<=6:
            W=c*((z[g.i]>=level)&(z[g.j]>=level))
            work+=.5*((W-prev)@((g.G@(u[:n]/sq))**2))
            prev=W
            R=D(1+k*loc/m)+D(1/sq)@g.G.T@D(W)@g.G@D(1/sq)
            diag=R.diagonal()[sources]
            if not a:moment=diag.mean()
            else:assert moment==diag.mean()
            M=sp.bmat([[R,mix],[mix.T,w2*sp.eye(ns)]],format='csr')
            assert np.max(np.abs(M).sum(axis=1))<=32 and w2>k
            H=(M/16-sp.eye(n+ns)).tocsr()
        u,v=propagate(H,u,v,C)
        field=.5*(u[:n]**2+v[:n]**2)
        edge=.5*W*(g.G@(u[:n]/sq))**2
        gate=.5*(v[n:]**2+(w2-k)*u[n:]**2+k*(u[n:]-u[sources]/sq[sources])**2)
        total=field.sum()+edge.sum()+gate.sum()
        inner=field[inside].sum()+charge@edge+gate.sum()
        rows.append(dict(time=(a+1)*8,export=(E-inner)/E,gate=gate.sum()/E,
            growth_work=work/E,balance=(total-E-work)/E,
            rms=np.sqrt(np.mean((u[:n][z>=21]/sq[z>=21])**2))))
    if band=='low' and not aligned:
        original=next(p for p in json.loads((BASE/'cooling.json').read_text()) if
                (p['index'],p['style'],p['band'],p['order'])==(i,style,band,order))
        assert rows==original['rows']
    out=dict(index=i,style=style,band=band,aligned=aligned,order=order,
        moment=moment,frequency_squared=w2,gate=rows[-1]['gate'],export=rows[-1]['export'],
        growth=rows[-1]['growth_work'],rms=max(z['rms'] for z in rows[-4:]),
        peak=max(r['export'] for r in rows),drift=max(abs(r['balance']) for r in rows),
        inward=-sum(min(0.,x) for x in np.diff([0.]+[r['export'] for r in rows])),
        samples=[rows[j-1] for j in (1,7,14,21,28)])
    print(i,style,band,aligned,order,out['gate'],out['export'],out['rms'],flush=True)
    return out

if __name__=='__main__':
    root,w=map(lambda s:Path(s).resolve(),sys.argv[1:])
    jobs=[(root,i,s,k,p,44) for i in range(150,154) for s in ('uniform','step','taper')
          for k in ('low','moment') for p in (False,True)]
    jobs.extend((root,150,'taper','moment',p,56) for p in (False,True))
    with ProcessPoolExecutor(5) as pool:
        dump(w/'emission.json',list(pool.map(run,jobs)))
