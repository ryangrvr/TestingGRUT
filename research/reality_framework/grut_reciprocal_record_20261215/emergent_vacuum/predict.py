"""No data from the scored magnetized pulse enter this calculation."""
from support import *
from calibrate import acquire
from prediction import targets
from fronts import CS,CHI,TAU
def predict(g,k,line):
    c=acquire(g)
    Q,T=g.hop(NU);s=solve(Q,np.ones(g.n))
    m0=m1=0.
    for phase in (0.,math.pi/2):
        p=np.cos(k*g.X+phase);p-=s@p/s.sum()
        m0+=p@solve(Q,p);m1+=p@(T@p)
    vn=np.sqrt(m1/m0)/k
    beta=targets(NU,c['gap'],c['static']['b'],c['inverse_static_susceptibility'],vn)
    # Vacuum record first squared moment for the unprojected vertex plane.
    r2=1+np.sum(4*np.sin(.5*k*(g.G@g.X))**2)/g.n
    u=1/np.sqrt(2);h=math.sqrt(1/u-u);cbk=beta['cB']*k
    expected={}
    for pol in (1,2):
        for live in (False,True):
            name=str(pol)+('live' if live else 'fixed')
            e=line[pol-1]
            W=np.array([[e*e,e*h,0.],[e*h,r2+1/u-1,beta['alpha']*cbk],
                     [0.,beta['alpha']*cbk,cbk**2]])
            if pol==2 or not live:W=W[:2,:2]
            val,v=np.linalg.eigh(W)
            weights=v[0]**2
            if pol==2:weights*=val/e**2
            assert val.min()>0 and abs(sum(weights)-1)<1e-12
            expected[name]=dict(frequencies=np.sqrt(val),weights=weights)
    return dict(k=k,frequencies_vacuum=line,record_rms=math.sqrt(r2),
        neutral_speed=vn,static=c['static'],alpha=beta['alpha'],cB=beta['cB'],targets=expected)
if __name__=='__main__':
    w=Path(sys.argv[1])
    scans=json.loads((w/'scan.json').read_text());output={}
    for n,series in scans.items():
        for a,scan in series.items():
            assert not scan['centers']
            k=scan['chosen_k'];rows=[r for r in scan['rows'] if abs(r['k']-k)<1.e-9]
            assert len(rows)==2 and [r['pol'] for r in rows]==[1,2]
            out=predict(read(w,int(n),a),k,[r['median'] for r in rows])
            output[n+a]=out
            print(n,a,out['neutral_speed'],out['targets']['1live'],flush=True)
    dump(w/'forecast.json',output)
