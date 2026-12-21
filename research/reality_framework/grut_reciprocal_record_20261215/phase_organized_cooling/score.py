"""One set of norms throughout. Include unconverged windows, negative controls and failed rows."""
from setup_chart import *
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
norm=np.linalg.norm
def rel(x,y):return norm(x-y)/max(1.e-29,norm(y))
def peak(x):return abs(x).max()
def read(p):return json.loads(p.read_text())
def apply(w,i):
    chart=read(w/'chart.json');f=w/'core'
    a,b,_=np.fromfile(f/'edges',np.int32).reshape(-1,3).T
    pos=np.fromfile(f/'points',np.int32).reshape(-1,3)
    n=len(pos);center=np.argmin(abs(pos).sum(axis=1))
    assert (pos[center]==0).all()
    dep=np.fromfile(f/'depth',np.int32);inside=dep>=21
    assert inside[center]
    far=dijkstra(csr_matrix((np.ones(len(a)),(a,b)),shape=(n,n)),directed=False,
                 unweighted=True,indices=center)>=4
    D=chart['amplitude']*np.fromfile(f/'ref').reshape(12,n)
    def scores(y,c,r,amp=1,alt=None):
        d=amp*D[:,inside];s=y[:,inside]
        worst=max(rel(dx,sx) for dx,sx in zip(d,s))
        z=dict(core=rel(d,s),worst=worst,far=rel(y[:,far],c[:,far]),
               far_share=(norm(c[:,far])/norm(c))**2,all_sites=rel(y,c),
               core_change=rel(r[:,inside],s),far_change=rel(r[:,far],y[:,far]))
        if alt is not None:
            z.update(transfer_core=rel(alt[:,inside],s),transfer_far=rel(alt[:,far],y[:,far]),
                     alt_far=rel(alt[:,far],c[:,far]),alt_core=rel(d,alt[:,inside]))
        z['pulse_pass']=bool(worst<.10 and z['far']<.001 and
                     max(v for k,v in z.items() if k.endswith('_change') or k.startswith('transfer_'))<.01)
        return z
    def get(key,step):return np.loadtxt(w/f'{key}{step}.txt')
    def obs(key,step):return np.fromfile(w/f'{key}{step}.y').reshape(-1,12,n)
    def y(key,j):return obs(key,j)[0]
    ans=dict(chart=chart,origin_depth=dep[center],remote_sites=sum(far),windows={},reduced=[],quiet=[])
    E=chart['initial'];m=chart['core_pilots']
    for j in ([16] if i==169 else [])+([32,64] if "quick" in sys.argv else [32,64,128]):
        u=get('even',j);assert u.shape==(901,7)
        ans['reduced'].append(dict(step=j,drift=peak(u[:,1]-E)/E,export=u[-1,2]/E,
               beyond12=u[-1,3]/E,peak_stock=u[-1,6],rms=u[-1,5],late_rms=u[-100:,5].mean(),
               history=u[::30,[0,2,3,5]]))
    for j in [48,96]:
        t=get('quiet',j)
        assert t.shape==(900,6)
        ans['quiet'].append(dict(step=j,turns=t[-1,1],miss=t[-1,2],qualify=t[-1,3],total=t[-1,4],minimum=t[-1,5]))
        if i==169:
            x=np.fromfile(w/f'Acold{j}.x').reshape(-1,m)
            assert np.array_equal(x[1:],np.fromfile(w/f'quiet{j}.x').reshape(-1,m))
    def window(key,cold,blank=None,alt=None,amp=1):
        def signal(j):return y(key,j)-(y(blank,j) if blank else 0.)
        def test(j,k):
            s=signal(j);c=y(cold,j)
            z=scores(s,c,signal(k),amp,y(alt,j) if alt else None)
            t=get(key,j);assert t.shape==(17,7)
            z.update(steps=j,post_drive_drift=peak(t[5:,1]),stock=t[-1,2],B=t[-1,3],
                     turns=t[-1,4],miss=t[-1,5],common_charge=peak(t[:,6]))
            if blank:z['blank_fraction']=norm(y(blank,j))/norm(c)
            return z
        ans['windows'][key]=[test(48,96),test(96,48)]
    for tag in ['first','last']:
        late=tag=='last'
        window(tag+'over',tag+'cold',alt='lastretry' if late else None)
        if i!=169:continue
        p='late' if late else 'start'
        window(p+'warm',p+'cold',p+'blank','transfer' if late else None)
        window(tag+'coupled',tag+'cold',alt='lasttransfer' if late else None)
        window(tag+'free',tag+'cold')
        window(tag+'weak',tag+'weakcold',amp=.1)
    if 'quick' not in sys.argv:
        ans['refinement']={}
        for name,last in [('first',768),('active',384)]:
            tag=name+'over';cold=name+'cold'
            if name=='active':window(tag,cold,alt='activeretry')
            q=[]
            for j in [s for s in [96,192,384,768] if s<=last]:
                s=y(tag,j);c=y(cold,j);r=y(tag,j//2);d=y(cold,j//2)
                z=scores(s,c,r)
                z.update(steps=j,change_in_difference=rel((r-d)[:,far],(s-c)[:,far]),
                         difference_drift=norm(((r-d)-(s-c))[:,far])/norm(c[:,far]),
                         B=get(tag,j)[-1,3],stock=get(tag,j)[-1,2],miss=get(tag,j)[-1,5],
                         turns=get(tag,j)[-1,4])
                if name=='active' and j==192:
                    alt=y('alt',j)
                    z.update(heat128_far=rel(alt[:,far],c[:,far]),heat128_core=rel(D[:,inside],alt[:,inside]),
                             thermal_change=rel(alt[:,far],s[:,far]),
                             thermal_change_in_difference=rel((s-c)[:,far],(alt-c)[:,far]))
                q.append(z)
            ans['refinement'][name]=q
    if i!=169:return ans
    window('brokenprobe','startcold','broken')
    ans['primary']={}
    for arm in 'ABC':
        for hot in [True,False]:
            key=arm if hot else arm+'cold'
            rows=[]
            def branch(key,j,k):
                data=obs(key,j);assert len(data)==4
                return data[2*k]-data[2*k+1]
            for j in [48,96]:
                x=get(key,j);assert x.shape==(901,23)
                r=x[-1];l=np.loadtxt(w/f'{key}{j}.events')
                assert l.shape[0]==m and (l[:,2]>=5).sum()==r[18]
                z=dict(step=j,drift=peak(x[:,1]),charge=peak(x[:,2]),exterior=r[3],beyond12=r[4],
                       pilot=r[5],emitter=r[6],lock=r[7],rms=r[8],late_rms=x[-100:,8].mean(),stock=r[9],
                       peakB=peak(x[:,10]),earlyB=peak(x[:101,10]),lateB=peak(x[-100:,10]),
                       late_mean_B=x[-100:,12].mean(),turns=r[13],miss=r[14],witness=r[15],away=r[16],
                       down=r[17],qualify=r[18],total=r[19],minimum=r[22],order=x[-100:,20].mean(),
                       local_order=x[-100:,21].mean(),history=x[::30,[0,3,4,5,8,10,18,19,20,21]])
                if hot:
                    z.update(export=r[3]/E,lower=(r[3]+min(0,r[5])-abs(r[1]))/E)
                if j==48 and (hot or arm=='A'):z['reverse']=np.loadtxt(w/f'{key}{j}.rev')
                for ix,k in enumerate(['first','last']):
                    c=branch(arm+'cold',j,ix)
                    z[k]=scores(branch(key,j,ix),c,branch(key,144-j,ix))
                    z[k]['blank_fraction']=norm(obs(key,j)[2*ix+1])/norm(c)
                rows.append(z)
            ans['primary'][key]=rows
    return ans
def continuous(w):
    rows=[]
    for j in [48,96]:
        x=np.loadtxt(w/f'continuous{j}.txt')
        assert len(x)==900
        y=np.fromfile(w/f'continuous{j}.y')
        assert np.array_equal(y,np.fromfile(w/f'firstcoupled{j}.y'))
        r=x[-1];hist=x[29::30,:16]
        z=dict(step=j,drift=peak(x[5:,1]),charge=peak(x[:,3]),stock=r[4],B=r[5],
               exchange=r[6],turns=r[7],miss=r[8],away=r[9],qualify=r[10],total=r[11],
               relative=r[12],outside21=r[13],outside12=r[14],pilot=r[15],history=hist)
        if j==96:
            z.update(source_work=r[16],net_energy=r[2],final_error=r[1]+r[2]-r[16])
        rows.append(z)
    return rows
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    result=[apply(w,169),apply(w/'second',162)]
    if 'quick' not in sys.argv:result[0]['continuous']=continuous(w)
    dump(w/'scores.json',result)
    for r in result:
        for k,(a,b) in r['windows'].items():
            print(r['chart']['core_sites'],k,' '.join('%.5g'%b.get(t,0) for t in
                  ['core','worst','far','far_change','alt_far','transfer_far','blank_fraction','B']))
        for k,(a,b) in r.get('primary',{}).items():
            print(k,[[round(b[t][j],5) for j in ['core','worst','far','far_change','blank_fraction']] for t in ['first','last']])
