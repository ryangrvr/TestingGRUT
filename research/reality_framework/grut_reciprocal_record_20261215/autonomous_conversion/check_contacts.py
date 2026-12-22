"""Independent first-contact check. Adaptive integration of one pilot and its spin state at a time.
It shares the projected matrices with the main solver, but neither its splitting, its interpolation
tables nor its event queue. Neighbouring links are not modelled, so the lower square witness is
assumed present and the shared weak latch is left out."""
from conversion_inputs import *
from concurrent.futures import ProcessPoolExecutor
from scipy.integrate import solve_ivp
N=16384;speed=np.sqrt(486)
def ground(k,b):return np.linalg.eigh(k+.125*b)[1][:,0].astype(complex)
def trip(job):
    k,b,a,t0,origin=job
    T=6*a/speed;beta=108/a**2
    def offset(t,shift):
        z=(t-origin)/T+shift;return abs(z-round(z))
    def mean(M,c):return float(np.real(np.vdot(c,M@c))/np.vdot(c,c).real)
    def rhs(t,y):
        x=min(max(y[0],0),1);r=np.sqrt(1+8*x);th=.5*np.pi*(r-1)
        W=.5625+.4375*np.cos(th);dW=-.875*np.pi*np.sin(th)/r
        c=y[2:14]+1j*y[14:]
        d=-1j*(k@c+W*(b@c))
        return np.r_[y[1],beta*(.5-dW*mean(b,c)/N),d.real,d.imag]
    def leg(t,x,v,c,down):
        hit=lambda t,y:y[0] if down else y[0]-1
        hit.terminal=True;hit.direction=-1 if down else 1
        turn=lambda t,y:y[1]
        turn.terminal=True
        z=solve_ivp(rhs,(t,t+12),np.r_[x,v,c.real,c.imag],method='DOP853',rtol=1e-9,atol=1e-11,events=[hit,turn])
        y=z.y[:,-1];assert z.status==1 and len(z.t_events[0]),'early turn'
        return z.t[-1],y[1],y[2:14]+1j*y[14:]
    t,v,c=leg(t0,1.,-speed/(2*a),ground(k,b),True)
    v=abs(v)
    if offset(t,.5)<1/36:
        # Enter the lower chamber. The spin state keeps evolving at full weight.
        E,Q=np.linalg.eigh(k+b);s=t
        while True:
            s+=1/18/v
            if offset(s,.5)<1/36:break
        c=Q@(np.exp(-1j*E*(s-t))*(Q.T@c));t=s
    t,v,c=leg(t,0.,v,c,False)
    margin=offset(t,0)-1/36
    return margin>=0,abs(margin),t
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();count=int(sys.argv[2])
    H={l:np.fromfile(w/f'tab8192_12_128_{l}',count=288).reshape(2,12,12) for l in (3,5)}
    freeze=json.loads((here/'forecast.json').read_text());rng=np.random.default_rng(163168)
    jobs=[];tagset=[];shift=0.
    for i in range(163,169):
        f=chart(w,i)/'core';A,_,origin,out=np.fromfile(f/'times').reshape(-1,4).T
        legs=np.fromfile(f/'length',np.int32);log=load(w,f'first{i}_128_1')
        for z in freeze:
            if z['chart']!=i:continue
            ids=np.flatnonzero((A==z['a'])&(legs==z['legs']))
            yes=np.array(z['expected'],int);no=np.setdiff1d(ids,yes)
            pick=np.r_[yes,rng.choice(no,min(count,len(no)),replace=False)]
            for e in pick:
                jobs.append((*H[z['legs']],A[e],out[e],origin[e]))
                first,back,rejected,blocked=log[e,[1,4,5,6]]
                assert abs(first-out[e])<1e-3;shift=max(shift,abs(first-out[e]))
                tagset.append((i,z['legs'],int(e),bool(e in yes),bool(rejected>=0 and (back<0 or rejected<back)),int(blocked)))
    with ProcessPoolExecutor(4) as pool:ans=list(pool.map(trip,jobs,chunksize=16))
    rows=[dict(chart=a,legs=l,pilot=e,called=c,logged=g,blocked=q,adaptive=bool(r[0]),margin=float(r[1]))
          for (a,l,e,c,g,q),r in zip(tagset,ans)]
    out=[]
    for l in (3,5):
        x=[r for r in rows if r['legs']==l]
        d=[r for r in x if r['adaptive']!=r['logged']]
        out.append(dict(legs=l,n=len(x),called=sum(r['called'] for r in x),logged=sum(r['logged'] for r in x),
            adaptive=sum(r['adaptive'] for r in x),differ=len(d),differ_unblocked=sum(not r['blocked'] for r in d),
            closest_agreement=min(r['margin'] for r in x if r['adaptive']==r['logged']),disagreements=d))
        print({k:v for k,v in out[-1].items() if k!='disagreements'})
    print('largest departure shift from the latch',shift)
    save(w/'check_contacts.json',dict(largest_departure_shift=float(shift),groups=out))
