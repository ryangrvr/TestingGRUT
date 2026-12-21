"""Predict first-contact rejection from the clamped ground energy before reading each track's log."""
from conversion_inputs import *
from scipy.integrate import quad
width=1/36
def wrap(a):return a-np.floor(a+.5)
def rule(w,l):
    k,b=np.fromfile(w/f'tab8192_12_128_{l}',count=288).reshape(2,12,12)
    def energy(y):return np.linalg.eigvalsh(k+y*b)[0]/16384
    ref=energy(.125);u=energy(1)-ref
    def invspeed(x):
        y=.5625+.4375*np.cos(.5*np.pi*(np.sqrt(1+8*x)-1))
        return 1/np.sqrt(1/16+x/2-energy(y)+ref)
    I,err=quad(invspeed,0,1,epsrel=1e-12,epsabs=1e-12)
    return dict(legs=l,cost=u,delay=I/4-.5,quadrature_error=err/4,lower_period=1/18/np.sqrt(1-16*u))
def precompute(phi,r):
    d=r['delay']
    arrival=wrap(phi+d)
    opened=abs(arrival)<width
    leave=arrival.copy()
    for j in range(1,100):
        attempt=wrap(arrival+j*r['lower_period'])
        ok=opened&(abs(attempt)<width)
        leave[ok]=attempt[ok]
        opened[ok]=False
        if not any(opened):break
    assert not any(opened)
    return abs(wrap(leave+d))>=width
def matrix(pos,true):
    tp=int((pos&true).sum());fp=int((pos&~true).sum())
    fn=int((~pos&true).sum());tn=int((~pos&~true).sum())
    return dict(tp=tp,fp=fp,fn=fn,tn=tn,precision=tp/(tp+fp) if tp+fp else None,
                recall=tp/(tp+fn) if tp+fn else None)
def run(p,w,i,a,l,r):
    f=chart(p,i)/'core'
    A,t,origin,out=np.fromfile(f/'times').reshape(-1,4).T
    use=(A==a)&(np.fromfile(f/'length',np.int32)==l)
    T=6*a/np.sqrt(486);origin=origin[use]
    phi=wrap((out[use]-origin)/T)
    pre=precompute(phi,r)
    rows=[]
    for k,g in [(128,1),(64,1),(128,0)]:
        z=load(w,f'first{i}_{k}_{g}')
        assert np.array_equal(z[:,0],np.arange(len(A)))
        idx,F,L,D,H,rej,blocked,miss,low,turn=z[use].T
        resolved=(H>=0)|(rej>=0)
        true=(rej>=0)&((H<0)|(rej<H))
        if not rows:base=true
        release=wrap((D-origin)/T+.5)
        # At a reflection go straight up. Witness-blocked reflections and a failed
        # lower aperture have the same kinematic delay when there is no release.
        cond=abs(wrap(np.where(D>=0,release,phi+r['delay'])+r['delay']))>=width
        rows.append(dict(k=k,latch=bool(g),n=len(idx),resolved=int(sum(resolved)),
            rejected=int(sum(true)),disagreements=int(sum(true!=base)),blocked=int(sum(blocked>0)),
            reflected_fail=int(sum((D<0)&true)),released_fail=int(sum((D>=0)&true)),
            unconditional=matrix(pre[resolved],true[resolved]),
            conditional=matrix(cond[resolved],true[resolved])))
    z=rows[0];q=z['unconditional']
    passed=z['resolved']==z['n'] and min(q['precision'] or 0,q['recall'] or 0)>=.8
    return dict(chart=i,a=a,legs=l,primary_pass=passed if l==3 and a==8 else None,rows=rows)
if __name__=='__main__':
    p,w=args()
    rules=[rule(w,l) for l in (3,5)]
    scores=[run(p,w,i,a,r['legs'],r) for a in (5,8) for i in (169,162) for r in rules]
    for z in scores:
        v=z['rows'][0]
        print(z['chart'],z['a'],z['legs'],v['n'],v['resolved'],v['rejected'],v['unconditional'],
              v['conditional']['tp'],[x['disagreements'] for x in z['rows']])
    save(w/'delay.json',dict(rules=rules,scores=scores))
