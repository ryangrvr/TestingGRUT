"""Direct nonlinear coherent comparator on the full open support, at held shear.
The switches use a new mean-field place availability, with no occupancy projection.
"""
from network import Graph
import numpy as np
from pathlib import Path
import sys,json,math
from concurrent.futures import ProcessPoolExecutor

class Live:
    def __init__(self,t):
        self.t=t;g=t.g;self.g=g
        self.on=np.zeros(len(g.tiles),bool)
        self.dest=g.j.copy()
        self.near=[set() for _ in g.tiles]
        self.weights=np.ones(g.e)
        tile=np.full(g.e,-1)
        for i,(l,r,*_) in enumerate(g.tiles):tile[l]=tile[r]=i
        for s in range(g.f):
            pair=tile[g.C.indices[g.C.indptr[s]:g.C.indptr[s+1]]]
            ids=set(pair)-{-1}
            for i in ids:self.near[i].update(ids-{i})
        self.axis=3*g.i+g.axis
        self.fa=3*g.base+g.normal
        self.bounds=np.cumsum([g.e,g.e]+[g.n]*6)
        self.state=np.zeros(self.bounds[-1])
        self.state[2*g.e:2*g.e+g.n]=t.r
        self.state[-2*g.n:-g.n]=t.nu
    def split(self,y):return np.split(y,self.bounds[:-1])
    def flux(self,A,E):
        g=self.g
        B=self.t.B*g.flux+g.C@A
        D=E.copy()
        e,f,_,r,_=g.tiles[self.on].T
        D[r]+=E[f]-E[e]
        vec=np.zeros(3*g.n);vec[self.fa]=B[:g.f]
        return B,D,vec
    def rhs(self,y,read=False):
        g=self.g;t=self.t;n=g.n
        A,E,r,h,p,q,v,z=self.split(y)
        B,D,b=self.flux(A,E)
        er=np.exp(-r)
        d=np.zeros(3*g.n);d[self.axis]=D
        raw=d.reshape(n,3)-h[:,None]*b.reshape(n,3)
        G=er[:,None]*raw
        w=B/(g.U@er)
        e0=.5*np.sum(raw*G,axis=1)
        ke=.5*(p*p+(q/er)**2)/v
        x=2*np.sinh(.5*r)**2+.5*er*h*h
        i,j=g.i,self.dest;dr=r[i]-r[j];dh=h[i]-h[j]
        f=v*.5
        assert f.min()>0 and f.max()<1
        s=np.sqrt(f*(1-f));theta=-z/27
        delta=theta[i]-theta[j];cs=np.cos(delta)
        stiff=self.weights*.5*(v[i]+v[j])
        cross=.5*er[i]*er[j]*dh**2
        V=2*np.sinh(.5*dr)**2+cross
        if read:
            energy=sum_array(e0+ke+v*(x-t.bias))+.5*(w@B)-t.source@A+stiff@V
            energy+=sum_array(f[i]+f[j]-2*s[i]*s[j]*cs)
            div=np.bincount(j,D,minlength=n)-np.bincount(i,D,minlength=n)
            wrong=np.bincount(j,E,minlength=n)-np.bincount(i,E,minlength=n)
            return energy,maxabs(div),maxabs(wrong)
        dA=G.ravel()[self.axis]
        a,c,_,l,_=g.tiles[self.on].T
        dA[a]-=dA[l];dA[c]+=dA[l]
        wgrad=w.copy();wgrad[:g.f]-=h[g.base]*G.ravel()[self.fa]
        dE=t.source-g.C.T@wgrad
        def out(x):return np.bincount(i,x,minlength=n)
        def inc(x):return np.bincount(j,x,minlength=n)
        def dif(x):return out(x)-inc(x)
        def both(x):return out(x)+inc(x)
        dp=e0-.5*er*(g.U.T@(w*w))-(q/er)**2/v-v*(np.sinh(r)-.5*er*h*h)
        dp+=both(stiff*cross)-dif(stiff*np.sinh(dr))
        dq=np.sum(G*b.reshape(n,3),axis=1)-v*er*h-dif(stiff*er[i]*er[j]*dh)
        dv=dif(-2*s[i]*s[j]*np.sin(delta)/27)
        dz=ke/v-x+t.bias-both(.5*self.weights*V)-.5*g.deg
        dz+=.5*(1-2*f)/s*(out(s[j]*cs)+inc(s[i]*cs))
        return np.concatenate([dA,dE,p/v,q/(v*er**2),dp,dq,dv,dz])
    def jumps(self,y,offers):
        g=self.g;_,E,r,h,p,q,v,z=self.split(y)
        _,D,b=self.flux(y[:g.e],E)
        s=np.sqrt((v/2)*(1-v/2));theta=-z/27
        def price(i,j,w):
            V=2*math.sinh(.5*(r[i]-r[j]))**2+.5*math.exp(-r[i]-r[j])*(h[i]-h[j])**2
            return .5*w*(v[i]+v[j])*V+.5*(v[i]+v[j])-2*s[i]*s[j]*math.cos(theta[i]-theta[j])
        work=0.;events=[]
        for idx,draw in offers:
            e,f,_,side,_=g.tiles[idx];a,c=g.i[e],g.i[f];o=g.i[side]
            sg=-1 if self.on[idx] else 1
            du=sg*(2-sum(int(self.on[k]) for k in self.near[idx]))
            allow=(1-v[a]/2)**g.marks[e]*(1-v[c]/2)**g.marks[f] if sg>0 else 1.
            if draw>=allow*math.exp(-max(0.,du)):continue
            d=sg*(E[f]-E[e])
            de=d*math.exp(-r[o])*(D[side]-h[o]*b[self.axis[side]]+.5*d)
            u,w=g.j[e],g.j[f]
            de+=sg*(price(a,w,.5)+price(c,u,.5)-price(a,u,1.)-price(c,w,1.))
            if draw>=allow*math.exp(-max(0.,du)-max(0.,de)):continue
            self.on[idx]=not self.on[idx];D[side]+=d
            self.dest[e],self.dest[f]=self.dest[f],self.dest[e]
            self.weights[e]=self.weights[f]=.5 if self.on[idx] else 1.
            work+=de;events.append(int(idx))
        return work,events

def sum_array(z):return float(np.sum(z))
def maxabs(z):return float(np.max(np.abs(z)))

def run(job):
    folder,a,refine=job
    c=json.loads((folder/'calibration.json').read_text())['32768'];g=Graph(folder,c['seed'])
    t=g.tangent(c['stock']/a**3,c['static']['b']/a**2)
    sys=Live(t);y=sys.state.copy()
    assert maxabs(sys.rhs(y))<1.e-9
    # A small, exactly closed square-loop impulse. No Poisson solve or Gauss cleanup.
    u=g.C[:g.f].T@((g.normal==2)*np.cos(g.X[g.base]+.5))
    y[g.e:2*g.e]=.0125*u/a**2
    initial,_,_=sys.rhs(y,True)
    work=0.;maxerr=0.;gauss=0.;wrong=0.;count=0.;ripple=0.
    rng=np.random.default_rng(782133)
    ticks=32;dt=1/(ticks*refine);events=[]
    for j in range(2*ticks):
        for _ in range(refine):
            k=sys.rhs(y);l=sys.rhs(y+.5*dt*k);m=sys.rhs(y+.5*dt*l);p=sys.rhs(y+dt*m)
            y+=dt/6*(k+2*l+2*m+p)
        attempts=rng.poisson(.1*len(g.tiles)/ticks)
        offers=zip(rng.integers(len(g.tiles),size=attempts),rng.random(attempts))
        de,ids=sys.jumps(y,offers)
        work+=de;events.extend((j,q) for q in ids)
        energy,d,bad=sys.rhs(y,True)
        maxerr=max(maxerr,abs(energy-initial-work))
        nu=sys.split(y)[-2]
        count=max(count,abs(np.mean(nu)/t.nu-1))
        ripple=max(ripple,maxabs(nu/t.nu-1))
        gauss=max(gauss,d);wrong=max(wrong,bad)
    print("constraint checks",a,refine,gauss,count,len(events),flush=True)
    assert gauss<1e-12 and count<1e-12
    if a>1:assert len(events)>0
    return dict(a=a,substeps=refine,total_events=len(events),active_at_end=int(sys.on.sum()),
                max_abs_gauss=gauss,wrong_transfer_residual=wrong,max_relative_total_drift=count,
                max_local_fraction_change=ripple,work=work,max_abs_energy_residual=maxerr,
                per_site_energy_error=maxerr/g.n),events,y

if __name__=="__main__":
    folder=Path(sys.argv[1])
    jobs=[(folder,a,f) for a in [1.,5.,8.] for f in (1,2)]
    with ProcessPoolExecutor(4) as pool:
        rows=[];previous=None
        for d,events,y in pool.map(run,jobs):
            if d["substeps"]==1:previous=(events,y)
            else:
                assert previous[0]==events
                d.update(max_state_refinement_difference=maxabs(y-previous[1]))
            print(d,flush=True)
            rows.append(d)
    (folder/'dynamics.json').write_text(json.dumps(rows,allow_nan=False,indent=2)+"\n")
