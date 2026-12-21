"""Positive-lag and contact-free tests of two counterexamples to low-rung uniqueness."""
import json,sys
from pathlib import Path
import mpmath as m
m.mp.dps=55
b,g,l=m.mpf(104)/9,m.mpf(127)/3,m.mpf(1280)/9
A=3/(1280*m.pi)
C=2*A/m.pi
def base(n):return n**4-b*n**2+g-l/n**2
S=g/2+l*m.zeta(2)
R=S+base(1)+base(2)
assert R>0 and base(3)>0 and 18>b
def low(q):return [q*R-base(1),(1-q)*R-base(2)]
def time(x,d):
    r=m.exp(-x)
    return (m.polylog(-4,r)-b*m.polylog(-2,r)+g*m.polylog(0,r)-l*m.polylog(2,r)
            +d[0]*r+d[1]*r*r)
def fraction(x,d):return (base(1)+d[0])*m.exp(-x)/time(x,d)
def cross(f,t):
    a,h=m.mpf('.01'),m.mpf('50')
    for _ in range(170):
        x=(a+h)/2
        if f(x)<t:a=x
        else:h=x
    return float((a+h)/2)
def shares(f):
    return dict(at1=float(f(1)),at2=float(f(2)),at4=float(f(4)),x90=cross(f,.9),x99=cross(f,.99))
def fifth(H,z,d):
    # Sum a_n/(z+nH)^6, then divide the derivative by the flat limit.
    a=z/H
    def moment(p):
        return sum(m.binomial(p,j)*(-a)**(p-j)*m.zeta(6-j,1+a) for j in range(p+1))
    # partial fractions for 1/(n^2 (n+a)^6)
    inverse=(m.zeta(2)/a**6-6*(m.digamma(1+a)+m.euler)/a**7+
             sum((7-j)*m.zeta(j,1+a)/a**(8-j) for j in range(2,7)))
    return 5*a*(moment(4)-b*moment(2)+g*moment(0)-l*inverse+
                sum(v/(j+a)**6 for j,v in enumerate(d,1)))
def im(y,d):
    # Im chi divided by C H^4, in the real-contact prescription in CUT.md.
    P=y**4+b*y**2+g+l/y**2
    return m.pi*P*m.coth(m.pi*y)/2-S/y-l/(2*y**3)+sum(v*y/(j*j+y*y) for j,v in enumerate(d,1))
def independent(y,d):
    # Direct convergent residual after polynomial division. Restore the assigned local terms.
    def term(n):return (y**4+b*y**2+g-l/n**2)/(n**2+y**2)
    n0=max(40,int(2*y))
    tail=m.sumem(term,[n0,m.inf])
    return y*(sum(term(m.mpf(i)) for i in range(1,n0))+tail+(b+y*y)/2+sum(v/(i*i+y*y) for i,v in enumerate(d,1)))
def test(q):
    d=low(q)
    out=dict(q=float(q),corrections=list(map(float,d)),shares=shares(lambda x:fraction(x,d)))
    assert g-l+d[0]>0 and g-l/4+d[1]>0 and g-l/9>0
    out['convergence']=[]
    for k in [1,2,4,8,16,64,256,1024]:
        H=m.mpf(1)/k
        out['convergence'].append(dict(H=float(H),lag_ratio=float(time(H,d)*H**5/24),
                                       fifth_ratio=float(fifth(H,1,d)),im_ratio=float(im(1/H,d)*2*H**4/m.pi)))
    def ab(n):return base(n)+(d[int(n)-1] if n<=2 else 0)
    err=[abs(time(1,d)-m.nsum(lambda n:ab(n)*m.exp(-n),[1,m.inf])),
         abs(fifth(m.mpf(1)/4,1,d)-20*m.nsum(lambda n:ab(n)/(n+4)**6,[1,m.inf]))]
    out['high_frequency']=[]
    for y in map(m.mpf,['.125','1','4','16','64','256','1024']):
        err.append(abs(im(y,d)/independent(y,d)-1))
        P=y**4+b*y**2+g+l/y**2
        out['high_frequency'].append(dict(y=float(y),scaled_residual=float((im(y,d)-m.pi*P/2)*y**3)))
    out['limit_residual']=float(-l/2-d[0]-4*d[1])
    out['max_sum_error']=float(max(err))
    assert max(err)<m.mpf('1e-38')
    assert abs(out['convergence'][-1]['lag_ratio']-1)<1e-6
    assert abs(out['convergence'][-1]['fifth_ratio']-1)<2e-6
    return out
if __name__=='__main__':
    laws={str(p):shares(lambda x:m.exp(-x)/m.polylog(-p,m.exp(-x))) for p in (1,3,4,5)}
    pairs=[test(m.mpf(i)/4) for i in (1,3)]
    out=dict(A=float(A),C=float(C),S=float(S),R=float(R),power=laws,models=pairs)
    print(laws,[(a['shares'],a['convergence'][-1],a['max_sum_error']) for a in pairs])
    (Path(sys.argv[1])/'cut.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
