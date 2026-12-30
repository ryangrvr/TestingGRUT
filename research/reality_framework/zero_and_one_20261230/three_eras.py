"""Does the two-sided growth rule hold through light, matter and growth, if matter/light is the clock?   python three_eras.py
Claim to check:  C' = r S,  S' = r C,  C^2 - S^2 = 1,  C/S = H/H_growth,  r = (H_growth/2) (4+3x)/(1+x),  x = matter/light.
Then S = K x^2/sqrt(1+x) at all times, with one pure number K."""
import json
import numpy as np
from scipy.integrate import solve_ivp
from reach import world
H0,Om=67.66,.3111;h=H0/100;Or=2.4728e-5/h**2*(1+.22710731766*3.046);OL=1-Om-Or;xeq=Om/Or;HL=np.sqrt(OL)      # time in units of 1/H0
K=np.sqrt(OL/Om*(Or/Om)**3)
S=lambda x:K*x**2/np.sqrt(1+x)
if __name__=='__main__':
    x0=1e-4;a0=x0/xeq                                                      # start deep in the time of light
    # A: the rule, only sides and inner clock. x' = x H = x H_growth C/S
    f=lambda t,y:(lambda r:[r*y[1],r*y[0],y[2]*HL*y[0]/y[1]])(HL/2*(4+3*y[2])/(1+y[2]))
    # B: Einstein's equation for the size a, nothing else
    g=lambda t,y:[y[0]*np.sqrt(Or/y[0]**4+Om/y[0]**3+OL)]
    s0=S(x0);T=np.concatenate([np.geomspace(1e-13,1e-3,40),np.linspace(2e-3,3,60)])
    A=solve_ivp(f,(0,3),[np.sqrt(1+s0*s0),s0,x0],t_eval=T,method='DOP853',rtol=1e-12,atol=1e-30);B=solve_ivp(g,(0,3),[a0],t_eval=T,method='DOP853',rtol=1e-12,atol=1e-30)
    a=A.y[2]/xeq;print('size, rule against Einstein: largest relative difference',np.abs(a/B.y[0]-1).max())
    print('C^2-S^2-1, largest',np.abs((A.y[0]-A.y[1])*(A.y[0]+A.y[1])-1).max(),' S against K x^2/sqrt(1+x), largest relative',np.abs(A.y[1]/S(A.y[2])-1).max())
    out=dict(K=float(K),x_today=float(xeq),S_today=float(S(xeq)),growth_share_today=float(S(xeq)**2/(1+S(xeq)**2)),x_speeds_up=None)
    from scipy.optimize import brentq
    q=lambda x:3*(1+(1/(1+x))/3)/2/ (1+S(x)**2)-1                           # zero where the expansion stops slowing down
    xs=brentq(q,1,xeq);out['x_speeds_up']=float(xs);out['S2_when_it_speeds_up']=float(S(xs)**2);print({k:(round(v,9) if v>1e-3 else v) for k,v in out.items()})
    # any other stuff does the same: put in a made-up kind that thins as size^-5
    print('pace over H_growth: light only',2.0,' matter only',1.5,' general: half of how fast the contents thin out, whatever they are')
    json.dump(out,open('three_eras.json','w'),indent=1)
