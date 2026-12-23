"""Run after the score, because banks_close_slowly failed. Two causes: banks.py works in double precision with matrix
elements up to 1e13, which puts its gaps off by 1% at pump 1e13 and by 6 to 11% above, and the limit law in TEST.md keeps
only its first term, which is 32 to 41% low there. The second alone would have failed the part. Here the levels are found by Sturm counting in quadruple precision, and the law is written in full.

Radial wave on the hyperbolic plane, matched to the pump's wall. Both sides are exact at large pump, with no fitted number.
  inner phase  arg G(2ir) - arg G(1/2+ir) - arg G(1/2+q+ir) - arg G(2k-1/2+ir)     (continuous dual Hahn polynomials)
  wall phase   (2r/3) ln(3 sqrt(P/8)) + arg G(1+2ir/3)                              (wall 4n^3/IP, a Bessel function)
The lowest level of charge q is where they add to pi/2."""
import json,subprocess,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.special import loggamma
from scipy.optimize import brentq
I=1.7;here=Path(__file__).resolve().parent
def phase(r,q,k,P):
    a=lambda z:loggamma(z).imag
    return a(2j*r)-a(.5+1j*r)-a(.5+q+1j*r)-a(2*k-.5+1j*r)+r*2/3*np.log(3*np.sqrt(P/8))+a(1+2j*r/3)-np.pi/2
def level(q,k,P):
    g=np.linspace(1e-6,4,4001);v=np.array([phase(r,q,k,P) for r in g]);i=np.flatnonzero((v[:-1]<0)&(v[1:]>=0))[0];return brentq(phase,g[i],g[i+1],args=(q,k,P))
def law(k,P):
    a,b=level(0,k,P),level(1,k,P);return a*a/2/I,(b*b-a*a)/2/I
def exact(exe,P,reach=8):
    n=min(int(400+reach*(P*I)**(1/3)),int(P//2));a,b=map(float,subprocess.check_output([exe,'16',repr(float(P)),str(n)]).split());return a,b-a
if __name__=='__main__':
    w=Path(sys.argv[1]);exe=w/'precise';subprocess.run(['g++','-O2',here/'precise.cpp','-o',exe,'-lquadmath'],check=True)
    P=[128,1e3,1e4,1e5,1e6,1e8,1e10,5e11,1e12,1e13,1e14,5e14,1e15,2e15]
    with ThreadPoolExecutor(4) as p:E=list(p.map(lambda x:exact(exe,x),P));wide=list(p.map(lambda x:exact(exe,x,14)[1],(1e5,1e8,1e10)))
    g=dict(zip(P,[e[1] for e in E]));rows=[dict(pump=x,above_threshold=e[0],gap=e[1],law=law(16,x)[1] if x>=1e5 else None) for x,e in zip(P,E)]
    out=dict(rows=rows,local_power_at_1e15=float(np.log(g[2e15]/g[5e14])/np.log(4)),change_with_wider_reach=[abs(a/g[x]-1) for a,x in zip(wide,(1e5,1e8,1e10))],law_beyond={f'{x:.0e}':law(16,x)[1] for x in(1e20,1e30,1e60,1e100)})
    (here/'limit.json').write_text(json.dumps(out,indent=1)+'\n')
    for r in rows:print(r)
    print(out['local_power_at_1e15'],out['change_with_wider_reach'],out['law_beyond'])
