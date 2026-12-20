"""Checks against both nonlinear codes; an additional moment prediction after scoring."""
from pathlib import Path
import subprocess,json,sys
import numpy as np
from network import Graph
from dynamics import Live,maxabs
from spectra import krylov,measure
HERE=Path(__file__).resolve().parent

def compare(g,t,w):
    # Directions in q=(A,r,-p_chi,nu), p=(E,p_r,chi,-27 theta).
    s=Live(t);n=g.n;e=g.e;K,M=t.matrices(True)
    rng=np.random.default_rng(g.seed)
    q,p=rng.normal(size=(2,K.shape[0]))*.1
    def pack(q,p):
        a,r,h,v=np.split(q,[e,e+n,e+2*n])
        E,pr,b,z=np.split(p,[e,e+n,e+2*n])
        return np.r_[a,E,r,b,pr,-h,v,z]
    expected=pack(M@p,-K@q)
    dx=pack(q,p);eps=1.e-5
    y=s.state
    got=(s.rhs(y+eps*dx)-s.rhs(y-eps*dx))/(2*eps)
    full=maxabs(got-expected)
    # Native archived tangent, at fixed site populations, suppress shear only.
    q[-n:]=0;p[-n:]=0
    K,M=t.matrices(False)
    def oldform(y):
        a,E,r,h,pr,ph,_,_=s.split(y)
        mate=np.zeros((n,8));mate[:,0]=r;mate[:,1]=h;mate[:,4]=pr;mate[:,5]=ph
        return np.r_[a,E,mate.ravel()]
    ref=oldform(pack(M@p,-K@q))
    base=y.copy();base[:e]=g.A0*t.B
    step=pack(q,p)
    np.r_[oldform(base+eps*step),oldform(base-eps*step)].tofile(w/'checkin')
    subprocess.run([str(w/'archive'),str(w/f's{g.seed}'),str(w/'checkin'),str(w/'checkout')],check=True)
    a,b=np.fromfile(w/"checkout").reshape(2,-1)
    old=maxabs((a-b)/(2*eps)-ref)
    assert old<2e-8 and full<2.e-8
    return dict(archived_absolute=old,new_absolute=full)

def pulse(K,M,x,order):
    # At t=1. Unit time Taylor series for the odd response.
    z=M@x;s=z.copy()
    for j in range(1,order+1):
        z=-(M@(K@z))/((2*j)*(2*j+1));s+=z
    return s

def monitor(g,t):
    n=g.n;e=g.e
    K,M=t.matrices(True);_,fixed=t.matrices(False)
    data=[]
    for pol in [1,2]:
        a=.0;b=.0;masses=.0;points=[]
        for phase in [0.,np.pi/2]:
            p=np.zeros(K.shape[0])
            p[:e]=g.impulse(1.,pol,phase);p/=np.linalg.norm(p)
            h=t.DB@p[:e]
            z=t.J.T@(t.F.T@h/t.nu)
            transfer=t.T@z
            predicted=z@transfer
            f=M@p;f0=f.copy()
            differences=[]
            for j in range(5):
                differences.append(p@(f-f0))
                if j==2:assert maxabs(f[-n:]-transfer)<1.e-13
                f=M@(K@f);f0=fixed@(K@f0)
            assert max(abs(np.array(differences[:4])))<1.e-12
            assert abs(differences[4]-predicted)<1e-11
            s=pulse(K,M,p,18);s2=pulse(K,M,p,24)
            assert maxabs(s-s2)<1e-13
            a+=np.linalg.norm(transfer)**2;b+=np.linalg.norm(s[-n:])**2
            masses+=predicted
            points.append(dict(fifth_norm=np.linalg.norm(transfer),ninth_difference=differences[4],
                              from_static=predicted,ripple_norm_at_one=np.linalg.norm(s[-n:])))
        data.append(dict(axis=pol,phases=points,fifth_rms=np.sqrt(.5*a),
                         ninth_mean=masses/2,at_one_rms=np.sqrt(.5*b)))
    return dict(pulses=data,ratio_fifth=data[0]["fifth_rms"]/data[1]["fifth_rms"],
                ratio_one=data[0]["at_one_rms"]/data[1]["at_one_rms"])

def empty(g,t,cal):
    # Same irregular pulse at B=0. The two transverse probes ought to have a
    # single sharp line on an ordered lattice, even before the record can move.
    y=g.tangent(t.nu,0.)
    v=y.V;M=y.DB
    result=[]
    for pol in (1,2):
        probes=[g.impulse(cal["gap"],pol,x) for x in (0.,np.pi/2)]
        items=[krylov(v,M,p,384) for p in probes]
        x,w=measure(items,384)
        freq=np.sqrt(np.maximum(x,0.));avg=w@freq
        result.append(dict(axis=pol,mean=avg,std=np.sqrt(w@((freq-avg)**2)),
                     near_unit=float(sum(w[abs(freq-1)<.05])),
                     near_unit_mesh=float(sum(w[abs(freq-2*np.sin(.5))<.05])),
                     mean_squared=w@x))
    return result

if __name__=="__main__":
    w=Path(sys.argv[1])
    subprocess.run(["g++","-O3","-std=c++17","-ffp-contract=off",str(HERE/"archive.cpp"),"-o",str(w/"archive")],check=True)
    out={}
    for n,c in json.loads((w/"calibration.json").read_text()).items():
        g=Graph(w,c["seed"]);t=g.tangent(c["stock"],c["static"]["b"])
        d=dict(validation=compare(g,t,w),time_signature=monitor(g,t),vacuum=empty(g,t,c))
        print(n,d['validation'],d['time_signature']['ratio_one'],d['vacuum'],flush=True)
        out[n]=d
    (w/"checks.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
