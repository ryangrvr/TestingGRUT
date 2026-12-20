"""One autonomous moving spring assembly. The two outer sections do no work."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,sys,math
import numpy as np
from scipy.integrate import solve_ivp

def weight(x):
    # Continue with constant weights past either impact for the event locator.
    x=min(max(x,0.),1.)
    r=math.sqrt(1+8*x);u=(r-1)*.5
    return 1-.875*math.sin(.5*math.pi*u)**2,-.875*math.pi*math.sin(math.pi*u)/r

def experiment(job,trace=None):
    a,l,mode,E=job
    T=6*a/math.sqrt(486);M=9*a*a/972
    inv=np.full(l+1,486/l);inv[0]=inv[-1]=1
    n=l+1
    def force(t,y):
        w,wx=weight(y[0])
        p=y[2:2+n];d=np.diff(p);e=p[-1]-p[0]
        out=np.empty_like(y)
        out[0]=y[1]/M;out[1]=.5-.5*wx*(l*(d@d)-e*e)
        out[2:2+n]=y[2+n:]*inv
        f=out[2+n:]
        f[0]=l*w*d[0]+(1-w)*e;f[-1]=-l*w*d[-1]-(1-w)*e
        f[1:-1]=l*w*np.diff(d)
        return out
    def energy(y):
        w=weight(y[0])[0];p=y[2:2+n];v=y[2+n:];d=np.diff(p)
        wave=.5*(l*w*(d@d)+(1-w)*(p[-1]-p[0])**2+v@(inv*v))
        return y[1]**2/(2*M)-.5*y[0]+wave,wave
    y0=np.zeros(2+2*n);y0[0]=1;y0[1]=-math.sqrt(2*M*9/16)
    if E:
        p=y0[2:2+n]
        if mode=='ends':p[:]=np.linspace(-.5,.5,n)
        else:p[1:-1]=np.sin(np.arange(1,l)*math.pi/l)
        p*=math.sqrt(E/energy(y0)[1])
    H0=1/16+E
    def reverse(y):
        z=y.copy();z[1]*=-1;z[2+n:]*=-1;return z
    def lower(t,y):return y[0]
    def turn(t,y):return y[1]
    def upper(t,y):return y[0]-1
    lower.direction=-1;turn.direction=upper.direction=1
    lower.terminal=turn.terminal=upper.terminal=True
    def passage(y,tol):
        def integrate(t,y,events):
            r=solve_ivp(force,(t,4*T),y,events=events,rtol=tol,atol=tol*.01,
                        method='DOP853',max_step=T/48)
            assert r.status==1
            return r,max(abs(energy(u)[0]-H0) for u in r.y.T)
        down,d1=integrate(0,y,[lower,turn])
        impact=len(down.t_events[0])>0;z=down.y[:,-1].copy()
        minimum=z[0];half=energy(z)[1]-E
        if impact:z[0]=0;z[1]*=-1
        up,d2=integrate(down.t[-1],z,upper)
        if trace is not None and not trace:
            for part in (down,up):
                trace.extend(zip(part.t/T,part.y[0]))
        final=up.y[:,-1].copy();final[0]=1.
        phase=up.t[-1]/T
        delta=abs(phase-round(phase))
        return final,dict(hit=impact,minimum=float(minimum),periods=float(phase),
                offset=float(delta),admit=bool(impact and delta<1/36),drift=float(max(d1,d2)),
                work_turn=float(half),work_end=float(energy(final)[1]-E))
    z,r=passage(y0,2e-12)
    q,s=passage(y0,5e-10)
    b,v=passage(reverse(z),2e-12)
    r.update(a=a,length=l,mode=mode,energy=E,refinement=float(np.max(abs(q-z))),
        phase_change=abs(s['periods']-r['periods']),same_decision=s['admit']==r['admit'] and s['hit']==r['hit'],
        backward=float(np.max(abs(reverse(b)-y0))),back_drift=v['drift'],
        reverse_time=abs(v['periods']-r['periods']),same_turn=v['hit']==r['hit'])
    return r
if __name__=='__main__':
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path.cwd()
    jobs=[(a,l,mode,E) for a in (5,23) for l in (3,5,7,9) for E in (0.,1/1024,1/64,1/16,1/4)
          for mode in (['ends','inside'] if E else ['empty'])]
    with ProcessPoolExecutor(4) as pool:rows=list(pool.map(experiment,jobs))
    (root/'reaction.json').write_text(json.dumps(rows,indent=1,allow_nan=False)+'\n')
    for k in ['drift','backward','back_drift','phase_change','refinement','reverse_time']:
        print(k,max(r[k] for r in rows))
    for E in sorted({r['energy'] for r in rows}):
        for mode in ['empty','ends','inside']:
            group=[r for r in rows if r['energy']==E and r['mode']==mode]
            if group:print(E,mode,sum(r['hit'] for r in group),sum(r['admit'] for r in group),
                           max(r['offset'] for r in group),max(abs(r['work_end']) for r in group))
