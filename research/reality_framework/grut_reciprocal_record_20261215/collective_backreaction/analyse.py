"""Scores retain each history, seed location, chamber events and refinement disagreements."""
from campaign import *
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
norm=np.linalg.norm
def ratio(a,b):return float(norm(a-b)/norm(b))
def one(w,i):
    n,b,e,M=map(int,(w/f'chart{i}/size').read_text().split())
    a,c,_=np.fromfile(w/f'chart{i}/edges',dtype=np.int32).reshape(-1,3).T
    B=np.fromfile(w/f'chart{i}/ref').reshape(12,n)
    adj=csr_matrix((np.ones(e),(a,c)),shape=(n,n))
    def get(name,j):return load(w/f'{name}{i}_{j}')
    def short(d):
        q,x,t,y,h,r=d;v=q[:,0]>=0
        assert np.all(q[v,0]<12)
        assert np.all(t[12:,1]<=v.sum())
        return dict(pilots=len(q),departed=int(v.sum()),departures=int(q[:,12].sum()),events=int(h[-1]),
            unresolved12=int(t[12,1]),unresolved16=int(t[16,1]),
            early=int((q[:,9]>0).sum()),missed=int((q[:,10]>0).sum()),touched_zero=int((q[:,8]>0).sum()),
            no_witness=int((q[:,11]>0).sum()),waiting_at_12=int(t[12,3]),min_hand_margin=min(q[:,7]),
            peak_B=max(q[:,3]),work=sum(q[:,5]),initial=h[3],balance=max(abs(t[:,8])),
            inverse=r,net_wave_change=t[-1,6]-t[0,6])
    def changed(d,f):
        q=d[0];p=f[0]
        return dict(early=int(((q[:,9]>0)!=(p[:,9]>0)).sum()),
            missed=int(((q[:,10]>0)!=(p[:,10]>0)).sum()),
            waiting12=int(((d[1][12]<1)!=(f[1][12]<1)).sum()),
            final=int((q[:,13]!=p[:,13]).sum()),field=ratio(d[3][:12],f[3][:12]))
    def clean(name,baseline):
        coarse=get(name,128);d=get(name,256);static=get(baseline,256)
        q,x,t,y,h,r=d;S=y[:12];ref=B*h[2]
        return dict(**short(d),change=changed(coarse,d),error=ratio(ref,S),
            static_error=ratio(B*static[4][2],static[3][:12]),switch=ratio(S,static[3][:12]),
            per_reading=norm(S-ref,axis=1)/norm(S,axis=1),
            stock_debit=h[4],min_remaining=h[5],max_local_debit=h[6],extra_inertia=h[7])
    row=dict(index=i)
    if i>=162:
        return dict(**row,slots=clean('slotslive','slotsfixed'))
    if i>=158:
        z=get('zero',128)
        init=short(z)
        parent=next(q for q in json.loads((BASE/'band.json').read_text()) if q['index']==i)
        assert np.array_equal(z[2][1:13,1],parent['primary']['fine']['moving'])
        clean0=get('smooth',256);weak=get('weak',256)
        row.update(zero=init,smooth=clean('smooth','static'),split=clean('splitlive','splitfixed'),
                   whole=clean('wholelive','wholefixed'),
                   weak=dict(**short(weak),error=ratio(weak[4][2]*B,weak[3][:12]),
                   refinement=changed(get('weak',128),weak),switch=ratio(weak[3][:12],get('static',256)[3][:12]*np.sqrt(.001))),
                   feedback_change=ratio(clean0[3][:12],get('inert',256)[3][:12]))
        seed=int(clean0[4][0])
        dist=dijkstra(adj,directed=False,unweighted=True,indices=[a[b+seed],c[b+seed]],min_only=True)
        radius=np.minimum(dist[a[b:]],dist[c[b:]])
        mask=np.arange(len(radius))!=seed
        row.update(seed=seed,incident=int(sum((radius==0)&mask)),localized=[])
        previous=None
        for sub in ([128,256,512,1024,2048,4096,8192] if i in [158,159] else [128,256,512,1024]):
            pair=get('pair',sub);only=get('seed',sub)
            q,x,t,y,h,r=pair
            assert int(h[0])==seed
            sig=y[:12]-only[3][:12]
            other=q[mask]
            late=(q[:,9]>0)|(q[:,10]>0)|(q[:,13]!=z[0][:,13])
            timing=(q[:,1]>=0)&(z[0][:,1]>=0)&mask
            shift=abs(q[timing,1]-z[0][timing,1])
            v=dict(sub=sub,**short(pair),seed_only=short(only),
                amplitude=h[1],alone_amplitude=only[4][1],arrival=q[seed,1],turns=q[seed,9],
                alone_arrival=only[0][seed,1],seed_minimum=q[seed,2],first=q[seed,0],
                other_early=int((other[:,9]>0).sum()),other_misses=int((other[:,10]>0).sum()),
                other_peak_B=max(other[:,3]),other_work_bound=max(other[:,6]),max_time_shift=max(shift),
                seed_only_other_misses=int((only[0][mask,10]>0).sum()),other_changes16=int(sum(late&mask)),
                other_changes12=int(sum((x[12]<1)&mask)),other_witness_changes=int(sum((q[:,11]!=z[0][:,11])&mask)),
                incremental_error=ratio(h[2]*B,sig),incremental_vs_clean=ratio(sig,clean0[3][:12]),
                shells=[dict(radius=k,tracks=int(sum(m0)),peak_B=max(q[m0,3]),missed=int(sum(q[m0,10]>0)))
                        for k in range(6) if np.any(m0:=(radius==k)&mask)])
            far=dist>=4
            target=h[2]*B
            v.update(far_share=(norm(target[:,far])/norm(target))**2,far_error=ratio(target[:,far],sig[:,far]),
                     far_disturbance=ratio(sig[:,far],clean0[3][:12,far]),
                     alone_other_early=int((only[0][mask,9]>0).sum()),alone_other_incomplete12=int(sum(only[1][12,mask]<1)),
                     alone_other_incomplete16=int(sum(only[0][mask,13]!=1)))
            if previous:
                v.update(change=changed(previous[0],pair),incremental_change=ratio(previous[1],sig),
                         far_change=ratio(previous[1][:,far],sig[:,far]))
            previous=pair,sig;row['localized'].append(v)
        response=get('both',256);source=get('quiet',256)
        row['muted']=dict(**short(response),incremental_error=ratio(response[4][2]*B,(response[3]-source[3])[:12]))
    owner=np.loadtxt(w/f'owners{i}',dtype=int)
    for k in ('bulk','pocket'):
        previous=None;rows=[]
        for j in (128,256,512):
            d=get(k,j);v=short(d);q=d[0]
            m0=np.isin(np.arange(len(q)),owner)
            v.update(sub=j,relative_balance=v['balance']/v['initial'],owners=int(m0.sum()),
                    affected_owner=int(sum((q[:,0]>=0)&m0)),outside_turn=int(sum((q[:,9]>0)&~m0)),
                    outside_miss=int(sum((q[:,10]>0)&~m0)),inside_miss=int(sum((q[:,10]>0)&m0)),
                    pending=d[2][:,1],blocked=d[2][:,4],upper=d[2][:,5])
            if previous:v['change']=changed(previous,d)
            previous=d;rows.append(v)
        row[k]=rows
    return row
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    if 'slots' in sys.argv:
        cap=json.loads((w/'capacity_inputs.json').read_text())
        rows=[]
        for c in cap:
            if not c.get('solvent'):
                rows.append(dict(index=c['index'],passed=False));continue
            r=one(w,c['index']);z=r['slots'];g=c['growth']
            r.update(old_pass=g['old_pass'],rings=g['rings'],max_speed=c['max_speed'])
            r['passed']=bool(g['old_pass'] and g['ready'] and c['solvent'] and z['departed']>0 and
                not z['unresolved12'] and z['error']<.1 and z['switch']<.01 and z['change']['field']<.01)
            rows.append(r)
        dump(w/'capacity.json',rows)
    else:
        dump(w/'results.json',[one(w,i) for i in [152,153,*base]])
