"""Apply the frozen gates mechanically. Every arm is retained, including failures.
Thresholds come from TEST_SPEC.md, SPIN_TEST.md, TIMING_TEST.md, TRANSFER_TEST.md and TRANSIT.md.
Readings of those texts that needed a choice are listed in IMPLEMENTATION.md."""
from conversion_inputs import *
import thermal,transit
from pulse import label as tag
from quantum import sizes,name
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
charts=(169,162)
norm=np.linalg.norm
WARN=1/14;SAFE=2/35
def rel(x,y):return float(norm(x-y)/max(1e-300,norm(y)))
def peak(x):return float(np.max(np.abs(x)))
def strength(e):return 'cold' if e is None else e
class Chart:
    def __init__(s,p,w,i):
        s.i=i;s.info=settings(p,i);s.m=s.info['core_pilots'];f=chart(p,i)/'core'
        a,b,_=np.fromfile(f/'edges',np.int32).reshape(-1,3).T
        pos=np.fromfile(f/'points',np.int32).reshape(-1,3);s.n=len(pos)
        c=np.argmin(abs(pos).sum(axis=1));assert not pos[c].any()
        s.inside=np.fromfile(f/'depth',np.int32)>=21;assert s.inside[c]
        s.far=dijkstra(csr_matrix((np.ones(len(a)),(a,b)),shape=(s.n,)*2),directed=False,unweighted=True,indices=c)>=4
        s.ref={5:s.info['amplitude']*np.fromfile(f/'ref').reshape(12,-1),
               10:s.info['amplitude']*np.fromfile(w/f'ref{i}').reshape(12,-1)}
def heat(c,row,trail,late):
    """Endpoint accounting of one unforced history. late names the three work columns."""
    t,E,o21,o12,f21,f12,pilot,wall,total,net=row[:10]
    turns,miss,trips,ok,least,away=map(int,row[16:22])
    reserve=c.m/16;gross=trips/2
    z=dict(time=int(t),heat=E,out21=o21,out12=o12,flux21=f21,flux12=f12,pilot=pilot,wall=wall,
        ledger_residual=total,ledger_peak=peak(trail[:,8]),transferred=net,heat_minus_transfer=E-net,
        **dict(zip(late,row[10:13])),positive=row[13],negative=row[14],stock=row[15],
        turns=turns,misses=miss,trips=trips,five=ok,pilots=c.m,least=least,away=away,
        dwell=row[22],slowest=row[23],reserve=reserve,gross=gross,
        efficiency21=o21/net if net else None,efficiency12=o12/net if net else None,
        current_error21=abs(f21-o21)/abs(o21) if o21 else None,
        current_error12=abs(f12-o12)/abs(o12) if o12 else None,
        debit_error=abs(-pilot-wall-E)/E if E else None,
        out_over_gross=o21/gross if gross else None,out_over_reserve=o21/reserve,
        reserve_over_gross=reserve/gross if gross else None)
    z['service']=bool(ok==c.m and turns==miss==0)
    z['transport']=bool(net>0 and o21/net>.70)
    z['balance']=bool(o21 and z['current_error21']<.01)
    z['gross70']=bool(gross and o21/gross>=.70)
    return z
primary_names=('initial_work','seat_work','wait_work');transit_names=('first_descent_work','ascent_work','descent_work')
def signal(c,w,T,live,cold,coarse,old=None,static=None,extra=None):
    """All twelve readings, direct receiver output. live, cold, coarse are stems of .y files."""
    def y(k):return np.fromfile(w/(k+'.y')).reshape(-1,c.n)
    L,K,R=y(live),y(cold),y(coarse);D=c.ref[T];f,q=c.far,c.inside
    assert len(L)==len(K)==len(R)==12
    a=load(w,live);b=load(w,cold)
    z=dict(T=T,remote=rel(L[:,f],K[:,f]),core=rel(L[:,q],K[:,q]),all_sites=rel(L,K),
        gauge_remote_live=rel(D[:,f],L[:,f]),gauge_remote_cold=rel(D[:,f],K[:,f]),
        gauge_core_live=rel(D[:,q],L[:,q]),gauge_core_cold=rel(D[:,q],K[:,q]),
        worst_core_live=max(rel(d,s) for d,s in zip(D[:,q],L[:,q])),
        worst_core_cold=max(rel(d,s) for d,s in zip(D[:,q],K[:,q])),
        change_remote=rel(R[:,f],L[:,f]),change_core=rel(R[:,q],L[:,q]))
    z['gauge_scalar_remote']=abs(z['gauge_remote_live']-z['gauge_remote_cold'])
    z['gauge_scalar_core']=abs(z['gauge_core_live']-z['gauge_core_cold'])
    if static:
        S=y(static)
        z.update(static_remote_live=rel(L[:,f],S[:,f]),static_remote_cold=rel(K[:,f],S[:,f]),
                 static_core_live=rel(L[:,q],S[:,q]))
        z['static_scalar_remote']=abs(z['static_remote_live']-z['static_remote_cold'])
    if extra:z['heat_step_remote']=rel(y(extra)[:,f],L[:,f]);z['heat_step_core']=rel(y(extra)[:,q],L[:,q])
    if old:
        O=y(old);z.update(old_gate_remote_live=rel(L[:,f],O[:,f]),old_gate_remote_cold=rel(K[:,f],O[:,f]),
                          old_gate_core_cold=rel(K[:,q],O[:,q]))
    if a.shape[1]==15:z.update(peakB=float(a[-1,3]),stock=float(a[-1,4]),turns=int(a[-1,6]),misses=int(a[-1,7]),
             ramps=int(a[-1,12]),returns=int(a[-1,13]),returns_cold=int(b[-1,13]),
             away_live=a[:,11].astype(int).tolist(),away_cold=b[:,11].astype(int).tolist(),
             drift=peak(a[T:,1]),momentum=peak(a[:,5]),warn=bool(a[-1,3]>WARN),above_safe=bool(a[-1,3]>SAFE))
    z['pass_excess']=z['remote']<.0005
    z['pass_remote']=z['remote']<.001
    z['pass_core']=z['worst_core_live']<.10
    z['pass_step']=max(v for k,v in z.items() if k.startswith(('change_','heat_step_')))<.01
    return z
def one(c,p,w):
    i=c.i;out=dict(chart=i,pilots=c.m,remote_sites=int(c.far.sum()),core_sites=int(c.inside.sum()))
    # 1. Heat.
    rows=[];e0=thermal.select(p,w)
    for stem,e,s in [('odd','cold',32),*[('odd',e,32) for e in (16,12,8)],('odd',e0,64),
                     *[('closed',e,32) for e in (16,12,8)]]:
        t=load(w,f'{stem}{i}_{e}_{s}');assert len(t)==901
        rows.append(dict(arm=stem,exponent=e,step=s,**heat(c,t[-1],t,primary_names),
                         history=t[::60,[0,1,2,3,6,17,18]] if s==64 or stem=='closed' else None))
    out.update(selected=e0,heat=rows)
    r=np.loadtxt(w/f'odd{i}_8_32_rev.rev');out['reverse']=dict(mismatch=int(r[0]),worst=peak(r[1:]))
    out['cosine_heat']=peak(load(w,f'cos{i}_8_32')[:,[1,9]])
    # 2. Signal.
    win=[]
    for begin in (0,849):
        for T in (5,10):
            for k,j in ((48,96),(96,48)):
                x=signal(c,w,T,tag(i,begin,T,k,'live'),tag(i,begin,T,k,'cold'),tag(i,begin,T,j,'live'),
                    static=tag(i,0,T,k,'static'),extra=tag(i,849,T,k,'live32') if begin and k==96 else None)
                win.append(dict(launch=begin,step=k,**x))
    out['windows']=win
    # 3. Finite stock.
    fin=[]
    for s in sizes:
        t=load(w,name(i,s,6,32,0));a=t[-1];assert a[0]==900
        z=dict(s=s,N=2*s,maxB=a[4],sampledB=a[5],visibleB=a[6],norm_error=a[7],pilot=a[8],spin_energy=a[9],
            heat=a[11],vacuum_cost=a[13],energy_drift=peak(t[:,1]-t[0,1]),turns=int(a[14]),misses=int(a[15]),
            trips=int(a[16]),five=int(a[17]),least=int(a[18]),
            miss_time=next((int(x[0]) for x in t if x[15]>0),None),
            history=t[::60,[0,14,15,16,17]])
        z['pass_service']=bool(z['five']==c.m and z['turns']==z['misses']==0)
        z['pass_B']=bool(max(a[4],a[6])<=WARN);z['below_safe']=bool(max(a[4],a[6])<=SAFE)
        z['harmonic']=bool(a[5]<.00015)
        for T in (5,10):
            k=name(i,s,6,48,T)
            u=signal(c,w,T,k,tag(i,0,T,48,'cold'),k);[u.pop(q) for q in ('change_remote','change_core','pass_step')]
            b=load(w,k)[-1];u.update(maxB=b[4],turns=int(b[14]),misses=int(b[15]));z[f'pulse{T}']=u
        z['pass_signal']=all(z[f'pulse{T}'][q] for T in (5,10) for q in ('pass_excess','pass_remote','pass_core'))
        z['qualifies']=z['pass_service'] and z['pass_B'] and z['pass_signal'];fin.append(z)
    out['finite']=fin
    ref=[]
    for s in (256,8192):
        a=load(w,name(i,s,12,64,0));b=load(w,name(i,s,6,32,0))[24]
        ref.append(dict(s=s,time=24,fine=dict(maxB=a[-1,4],turns=int(a[-1,14]),misses=int(a[-1,15]),drift=peak(a[:,1]-a[0,1])),
                        coarse=dict(maxB=b[4],turns=int(b[14]),misses=int(b[15]))))
    out['finite_refined']=ref
    # Control for waiting.
    et=transit.select(p,w);rows=[]
    for mode,e,s in [*[('run',e,32) for e in (None,16,12,8)],('run',None,64),('run',et,64),('closed',8,32)]:
        t=load(w,transit.label(i,e,s,mode));assert len(t)==961
        for at in (900,960):
            z=heat(c,t[at],t[:at+1],transit_names);z['seated']=t[at,24]
            rows.append(dict(arm=mode,exponent=strength(e),step=s,**z,
                history=t[::60,[0,1,2,3,6,17,18]] if at==960 and s==64 and e else None))
    r=np.loadtxt(w/(transit.label(i,8,32,'reverse')+'.rev'));q=load(w,transit.label(i,None,64,'pair'))
    P=[]
    for T in (5,10):
        for k,j in ((48,96),(96,48)):
            g=lambda e,k:transit.label(i,e,k,f'pulse{T}')
            P.append(dict(step=k,**signal(c,w,T,g(et,k),g(None,k),g(et,j),old=tag(i,0,T,k,'cold'),static=tag(i,0,T,k,'static'))))
    half=lambda k:float(q[np.argmax(q[:,k]<.5),0]) if (q[:,k]<.5).any() else None
    out['transit']=dict(selected=et,heat=rows,reverse=dict(mismatch=int(r[0]),worst=peak(r[1:])),windows=P,
        pair=dict(link=int(q[0,6]),depth=int(q[0,7]),half_pair=half(2),half_two=half(3),half_four=half(4),
                  drift=peak(q[:,1]/q[0,1]-1),history=q[::5,:6]))
    return out
def verdict(z,w):
    fine=[next(r for r in c['heat'] if r['arm']=='odd' and r['step']==64) for c in z]
    scan=lambda c,e:next(r for r in c['heat'] if r['arm']=='odd' and r['exponent']==e and r['step']==32)
    tr=[next(r for r in c['transit']['heat'] if r['arm']=='run' and r['step']==64 and r['exponent']!='cold' and r['time']==t)
        for c in z for t in (900,960)]
    win=[x for c in z for x in c['windows'] if x['step']==96]
    tw=[x for c in z for x in c['transit']['windows'] if x['step']==96]
    delay=json.loads((w/'delay.json').read_text());transfer=json.loads((w/'transfer.json').read_text())
    three=[x for x in delay['scores'] if x['legs']==3 and x['a']==8]
    pooled=next(x for x in transfer['totals'] if x['legs']==3 and x['chart'] is None and x['k']==128)
    k=lambda rows,key:all(r[key] for r in rows)
    return dict(
        heat=dict(selected=z[0]['selected'],service_by_exponent={e:all(scan(c,e)['service'] for c in z) for e in (16,12,8)},
            transport_by_exponent={e:all(scan(c,e)['transport'] for c in z) for e in (16,12,8)},
            service=k(fine,'service'),transport70=k(fine,'transport'),current_balance=k(fine,'balance'),
            gross70=k(fine,'gross70'),gross70_possible=all(r['reserve_over_gross']>=.70 for r in fine),
            passed=k(fine,'service') and k(fine,'transport') and k(fine,'balance') and k(fine,'gross70')),
        signal=dict(excess=k(win,'pass_excess'),remote=k(win,'pass_remote'),core=k(win,'pass_core'),step=k(win,'pass_step'),
            no_warning=not any(x['warn'] for x in win),
            passed=all(k(win,q) for q in ('pass_excess','pass_remote','pass_core','pass_step'))),
        finite=dict(qualifying=[s for j,s in enumerate(sizes) if all(c['finite'][j]['qualifies'] for c in z)],
            service=[s for j,s in enumerate(sizes) if all(c['finite'][j]['pass_service'] for c in z)],
            signal=[s for j,s in enumerate(sizes) if all(c['finite'][j]['pass_signal'] for c in z)],
            B=[s for j,s in enumerate(sizes) if all(c['finite'][j]['pass_B'] for c in z)]),
        timing=dict(passed=len(three)==2 and all(x['primary_pass'] for x in three)),
        transfer=dict(**pooled,passed=bool(pooled['unresolved']==0 and min(pooled['precision'] or 0,pooled['recall'] or 0)>=.8)),
        transit=dict(selected=z[0]['transit']['selected'],service=k(tr,'service'),transport70=k(tr,'transport'),
            current_balance=k(tr,'balance'),gross70=k(tr,'gross70'),
            shut_gate_cold=all(r['heat']==0 for c in z for r in c['transit']['heat'] if r['arm']=='closed'),
            signal={q:k(tw,q) for q in ('pass_excess','pass_remote','pass_core','pass_step')}))
if __name__=='__main__':
    p,w=args()
    z=[one(Chart(p,w,i),p,w) for i in charts]
    v=verdict(z,w);save(w/'scores.json',dict(verdict=v,charts=z))
    print(json.dumps(v,indent=1,default=lambda a:a.tolist()))
