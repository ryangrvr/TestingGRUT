"""Matched positive-lag examples and a contact-independent dispersion measurement."""
from pathlib import Path
import sys,json
import mpmath as m
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase_organized_cooling'))
from cut import low,S,R,fifth,time,b,g,l,C,base
m.mp.dps=120
q1=m.mpf(1)/4;q2=3*q1
def explicit(q):
    d=low(q)
    return 1/m.mpf(252)+b/120+g/12+l*m.euler-d[0]-2*d[1]
def full(U,q,x,shift=0):
    # One deliberately polynomial completion at fixed midpoint with quarantined fifth order set to zero.
    a=1-8*U**3+6*U**4+16*U**6
    B=b+472*U/9-220*U**2/3-3448*U**4/9
    G=g+1104*U**2
    h=lambda n:a*n**4-B*n**2+G-l/n**2
    pool=G/2+l*m.zeta(2)+h(1)+h(2)
    # An optional redistribution vanishes on the zero-midpoint slice.
    r=q+shift*U
    assert pool>0 and h(3)>0 and 18*a>B and 0<r<1
    d1=r*pool-h(1);d2=(1-r)*pool-h(2)
    z=m.exp(-x)
    val=a*m.polylog(-4,z)-B*m.polylog(-2,z)+G*m.polylog(0,z)-l*m.polylog(2,z)+d1*z+d2*z*z
    return val,pool
def check(q):
    # chi/C after five z derivatives at z=1, subtract all leading terms.
    # d^5 (-z^4 log z, +z^2 log z, -log z)=(-24,4,-24).
    out=[]
    for j in [4,8,12,16,20,24,28,32]:
        H=m.mpf(2)**-j
        # -2*b*H^2 /t^3 -> +b*H^2*z^2 log(z)
        scaled=-24*fifth(H,1,low(q))
        rem=(scaled+24-4*b*H**2+24*g*H**4)/(-720*H**6)
        estimated=rem-l*(m.log(1/H)-m.harmonic(6)+1)
        # Positive lag at Delta=1. Here kappa differs by lambda times the digamma at 2.
        kt=(time(H,low(q))*H**5-24+2*b*H**2-g*H**4)/H**6+l*m.log(H)-l*(1-m.euler)
        out.append(dict(k=j,derivative=float(estimated),lag=float(kt),error=float(abs(estimated-explicit(q))),
                        error_lag=float(abs(kt-explicit(q)))))
    print(out[-2:],explicit(q));assert max(out[-1]['error'],out[-1]['error_lag'])<1e-6
    return dict(q=float(q),constant=float(explicit(q)),normalized=float(C*explicit(q)),checks=out)
def run():
    eta=R/2
    assert abs(explicit(q2)-explicit(q1)-eta)<m.mpf('1.e-50')
    roots=[check(q) for q in [q1,q2]]
    lag=[]
    for u in [-1,0,1]:
        U=m.mpf(u)/256;rows=[]
        for i in range(4,65):
            x=m.mpf(i)/16
            f,pool=full(U,q1,x);h,_=full(U,q2,x)
            d=pool/2*(m.exp(-x)-m.exp(-2*x))
            assert abs(h-f-d)<m.mpf('1e-55')
            if not u:assert abs(f-time(x,low(q1)))<m.mpf('1e-50')
            # Same certified orders, same old slice, different off-midpoint response.
            v,_=full(U,q2,x,8);a,_=full(U,q1,x,-8)
            rows.append(dict(x=float(x),ratio=float(h/f),alternative=float(v/a),difference=float(d)))
        lag.append(dict(U=float(U),pool=float(pool),rows=rows))
    freq=[]
    for power in range(1,10):
        y=m.mpf(2)**power;z=-1j*y
        F=eta/((z+1)*(z+2))
        assert abs(m.re(F)-eta*(2-y*y)/((y*y+1)*(y*y+4)))<1e-50
        freq.append(dict(y=float(y),scaled_real=float(-y*y*m.re(F)),scaled_imaginary=float(y**3*m.im(F))))
    return dict(eta=float(eta),difference=float(C*eta),lambda_log=float(l),families=roots,lag=lag,frequency=freq)
if __name__=='__main__':
    r=run()
    print(r['eta'],r['difference'],[(q['constant'],q['checks'][-1]) for q in r['families']])
    for a in r['lag']:print(a['U'],[round(a['rows'][k]['ratio'],6) for k in [0,4,12,28,60]])
    (Path(sys.argv[1])/'dispersion.json').write_text(json.dumps(r,indent=1,allow_nan=False)+'\n')
