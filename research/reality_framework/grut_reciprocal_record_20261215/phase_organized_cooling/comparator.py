"""Independent held-parameter comparators for the archived charged optical branches."""
import math,sys,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
mp.mp.dps=55
def bi(t,x,y):
    return -x+t*(x*x+y*y)/(1+t*x+mp.sqrt(1+2*t*x-(t*y)**2))
def mass(a,x,y):
    def c(t):return t/(1+t*x+mp.sqrt(1+2*t*x-(t*y)**2))
    return a/(2*(c(1)-c(1-a)))
def compare(a):
    # a is the fraction of the static coefficient carried by exchange.
    x=F(1,2);f=1-a+a/(1-x)
    assert f==(2 if a==1 else F(3,2))
    for v in [F(n,13) for n in range(-26,13)]:
        target=1/(1-v) if a==1 else (1+1/(1-v))/2
        assert target==1-a+a/(1-v)
    a=mp.mpf(a.numerator)/a.denominator
    # Minimal quartic and sixth-order magnetic terms by independent series.
    L=lambda b:bi(1-a,b*b/2,0)+a*b**4/8
    c4=mp.diff(L,0,4)/math.factorial(4);c6=mp.diff(L,0,6)/math.factorial(6)
    r=-c6/(4*c4*c4)
    assert abs(r-(1-a)**2)<1e-40 and abs(c4-mp.mpf(1)/8)<1e-40
    errors=[]
    for k in range(17):
        for j in range(-4,5):
            x=mp.mpf(k-3)/12;y=mp.mpf(j)/10
            H=mass(a,x,y);u=mp.sqrt(a)*x/H;v=mp.sqrt(a)*y/H
            z=bi(1-a,x,y)+mp.sqrt(a)*(x*u+y*v)-H*(u*u+v*v)/2
            errors.append(abs(z-bi(1,x,y)))
    rows=[]
    for b in map(mp.mpf,['0','.125','.25','.5','1']):
        p=mp.sqrt(1+b*b);q=mp.sqrt(1+(1-a)*b*b)
        H=mass(a,b*b/2,0)
        assert abs(H-(p+q)*(p+1)*(q+1)/8)<1e-48
        u=mp.sqrt(a)*b*b/(2*H)
        def live(B,E,u,v):
            x=(B*B-E*E)/2;y=B*E
            return bi(1-a,x,y)+mp.sqrt(a)*(x*u+y*v)-mass(a,x,y)*(u*u+v*v)/2
        # Legendre transform at fixed electric displacement.
        eps=mp.diff(lambda E:live(b,E,u,0),0,2)
        M=-mp.diff(lambda B:live(B,0,u,0),b,2)
        H1=-mp.diff(lambda U:live(b,0,U,0),u,2)
        H2=-mp.diff(lambda V:live(b,0,u,V),0,2)+mp.diff(lambda E,V:live(b,E,u,V),(0,0),(1,1))**2/eps
        errors.extend([abs(H1-H),abs(eps-p+a*b*b/H),abs(H2-H*p/eps)])
        assert eps>0 and M>0
        old=[mp.sqrt(p)]*2 if a==1 else [mp.sqrt(mp.sqrt(p)/((1+p)/2)),mp.sqrt((1+p)/(2*mp.sqrt(p)))]
        rows.append(dict(B=float(b),old_gaps=list(map(float,old)),even=float(mp.sqrt(H1)),
                         odd=float(mp.sqrt(H2)),epsilon_parallel=float(eps),
                         principal_speeds_squared=[float(p*M),float(1/(p*eps))]))
    assert max(errors)<mp.mpf('1e-45')
    return dict(exchange=float(a),vacuum_at_half=float(f),magnetic_ratio_minimal=float(r),
                even_ratio=(rows[-1]["even"]**4-1)/(4*(rows[-2]["even"]**4-1)),
                odd_ratio=(rows[-1]["odd"]**4-1)/(4*(rows[-2]["odd"]**4-1)),
                tolerance_check=float(max(errors)),static_checks=153,matched=rows)
def hazards():
    from math import comb
    trials=0
    for C in range(1,65):
        for M in range(1,C+1):
            for n in range(C-M+1):
                R=F(comb(C-n-1,M),comb(C-n,M))
                assert F(C-n,C)*(1-R)==F(M,C)
                trials+=1
    return trials
if __name__=='__main__':
    result=dict(hazard_identities=hazards(),comparators=[compare(a) for a in [F(1),F(1,2)]])
    for c in result['comparators']:print(c['matched'][-1],c['tolerance_check'])
    (Path(sys.argv[1])/'comparator.json').write_text(json.dumps(result,indent=1)+'\n')
