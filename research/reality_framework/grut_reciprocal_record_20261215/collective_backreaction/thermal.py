"""Replay the original oscillator problem. Translate its final energy in two explicit ways."""
from chart_inputs import *
import cooling

def archive(job):
    v,w,i,style,band=job
    snapshots=[]
    step=cooling.propagate
    def remember(*args):
        result=step(*args)
        if len(snapshots)==27:keep.append(result)
        snapshots.append(1)
        return result
    keep=[];cooling.propagate=remember
    try:z=cooling.one((v,i,style,band,44))
    finally:cooling.propagate=step
    r=z['rows'];x=r[-1]
    if i<=153:
        old=next(p for p in json.loads((BASE/'cooling.json').read_text()) if
                (p['index'],p['style'],p['band'],p['order'])==(i,style,band,44))
        assert z==old
    flux=np.diff([0.]+[q['export'] for q in r])
    out=dict(index=i,band=band,style=style,old=i<=153,gate=x['gate'],record=1-x['export']-x['gate'],
             net=x['export'],growth=x['growth_work'],inward=-sum(flux[flux<0]),outward=sum(flux[flux>0]),
             BypassPresent=False,balance=x['balance'],emitters=z['emitters'])
    if style!='uniform' or band!='low' or i<152:return out
    g,b,_=graph(v,i);n=g.n;u,t=keep[0]
    inside=depth(g.i,g.j,n)>=12
    ids=np.flatnonzero(inside[g.i[b:]]&inside[g.j[b:]])
    sources,h=np.unique(g.i[b:][ids],return_index=True)
    owner=ids[h];assert len(owner)==z['emitters']
    w2=1+4*np.sin(np.pi/8)**2;k=.25
    m=(30-g.deg/2)/27
    c=2*m[g.i]*m[g.j]/(m[g.i]+m[g.j])
    R=u[:n]/np.sqrt(m)
    edge=.5*c*(g.G@R)**2
    site=.5*(u[:n]**2+t[:n]**2)+.5*(np.bincount(g.i,edge,minlength=n)+np.bincount(g.j,edge,minlength=n))
    emitter=.5*(t[n:]**2+(w2-k)*u[n:]**2+k*(u[n:]-R[sources])**2)
    total=site.sum()+emitter.sum()
    assert abs(emitter.sum()-.5*len(owner)*x['gate'])<1e-9
    assert abs(total-.5*len(owner)*(1+x['growth_work']))<1e-8
    z0=w/f'chart{i}';length=np.fromfile(z0/'length',dtype=np.int32)
    start=n+np.cumsum(length-1)-(length-1);N=n+sum(length-1)
    mass=6/g.deg*((60-g.deg)/54)**2
    out.update(total=total,record_energy=site.sum(),emitter_energy=emitter.sum())
    np.savetxt(w/f'owners{i}',owner,fmt='%d')
    for pocket in [0,1]:
        phase=np.zeros(N);momentum=np.zeros(N)
        energies=site.copy();sgn=t[:n].copy()
        if pocket:
            for e,amount,sign in zip(owner,emitter,t[n:]):
                l=length[e];s=start[e]
                a=np.sin(np.pi*np.arange(1,l)/l)
                stiffness=.5*l/8*np.sum(np.diff(np.r_[0.,a,0.])**2)
                phase[s:s+l-1]=np.copysign(np.sqrt(amount/stiffness),sign)*a
        else:
            energies[sources]+=emitter
            sgn[sources]=t[n:]
        p=np.copysign(np.sqrt(2*mass*energies),sgn)
        p-=mass*(sum(p)/sum(mass))
        p*=np.sqrt(energies.sum()/(.5*np.sum(p**2/mass)))
        momentum[:n]=p
        assert abs(np.sum(p))<1.e-9
        tag='pocket' if pocket else 'bulk'
        np.r_[momentum,phase].tofile(w/f'{tag}{i}.heat')
    print(i,total,flush=True)
    return out
if __name__=='__main__':
    v,w=map(lambda x:Path(x).resolve(),sys.argv[1:])
    jobs=[(v,w,i,s,k) for i in range(150,154) for s in ('uniform','step','taper') for k in ('low','high')]
    jobs.extend((v,w,i,'uniform','low') for i in range(158,162))
    with ProcessPoolExecutor(4) as pool:dump(w/'thermal.json',list(pool.map(archive,jobs)))
