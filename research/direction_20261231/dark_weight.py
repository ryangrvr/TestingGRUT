"""How much dark matter does the burst make if its weight is what the law says?   ZERO_AND_ONE=<builder's folder> python dark_weight.py"""
import os,sys,json,numpy as np;sys.path.insert(0,os.environ['ZERO_AND_ONE'])
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from yardstick_burst import burst,longwise,k6,M,g
I,qq=longwise();peak=qq[np.argmax(qq[:,1]),0];H0=1.4562e-33*1e-9;Om=.2643
def path(e,H1):
    """the swing through the burst and the first swings after it. time in e-folds. units: M = 1. returns b(N), H(N) with N counted to the end of the burst"""
    # hill C (sinh(k6 q) - e)^2, with C fixed by H1 at the start
    o=burst(e,2.9e10);q0=o['q']-.15;C=3*(o['H']/M)**2/(np.sinh(k6*o['q'])-e)**2;U=lambda q:C*(np.sinh(k6*q)-e)**2;dU=lambda q:2*C*k6*np.cosh(k6*q)*(np.sinh(k6*q)-e)
    def f(n,y):q,p=y;h2=U(q)/(3-p*p/2);return [p,-(3-p*p/2)*p-dU(q)/h2]
    end=lambda n,y:y[1]**2/2-1;end.terminal=False;end.direction=1
    s=solve_ivp(f,(0,o['N']+20),[q0,0.],events=end,rtol=1e-9,atol=1e-11,dense_output=True,method='DOP853');ne=s.t_events[0][0];H=lambda n:np.sqrt(U(s.sol(n)[0])/(3-s.sol(n)[1]**2/2))
    return o,ne,(lambda n:np.sinh(k6*s.sol(ne-n)[0])),(lambda n:H(ne-n)*M),(lambda n:s.sol(ne-n)),C
def lengthwise(e,kN):
    """one lengthwise wave through the burst with the weight growing as sqrt(1+b^2): is it frozen, and at which value? compared with (k H / 2 pi m) at the moment when it leaves the edge"""
    o,ne,b,H,s,C=path(e,None);k=np.exp(-kN)*H(kN)/M;W=lambda n:1+b(-n)**2                                                     # n = -N ; a = e^n at the end = 1
    # field pi of the lengthwise wave: action a^3 W (dpi/dt)^2 - a W k^2 pi^2 ; canonical z = a sqrt(W)
    def f(n,y):
        h=H(-n)/M;d=1e-4;eps=-(np.log(H(-n-d))-np.log(H(-n+d)))/(2*d);dW=(np.log(W(n+d))-np.log(W(n-d)))/(2*d);p=y[:2];v=y[2:];return np.r_[v,-(3-eps+dW)*v-(k*np.exp(-n)/h)**2*p]
    n0=-kN-3.2;h=H(-n0)/M;a0=np.exp(n0);z=a0*np.sqrt(W(n0));u=1/np.sqrt(2*k);y0=[u/z,0.,-u/z,-k/(a0*h)*u/z]                 # Bunch-Davies, phase 0 : pi = u/z, dpi/dn = (-ik/aH - 1) u/z
    r=solve_ivp(f,(n0,0.),y0,rtol=1e-7,atol=1e-30,method='DOP853',max_step=.1);amp=np.hypot(r.y[0],r.y[1])*np.sqrt(k**3/2/np.pi**2);want=H(kN)/M/(2*np.pi*np.sqrt(W(-kN)));return amp[-1]/want,amp[-1]/np.interp(-kN+3,r.t,amp)
def weight(e,Trh):
    o,ne,b,H,s,C=path(e,None);o=burst(e,Trh)
    def share(m):                                                 # m = weight today, eV
        T=np.sqrt(m*M*1e9/np.sqrt(np.pi**2/90*g));x=(2.35e-4/T)*(3.91/g)**(1/3);kst=x*m*peak;N=o['N']-np.log(kst/3.197e-31);N=min(max(N,1.),o['N']);G=(1+e*e)/(1+b(N)**2);rho=I*(H(N)*1e9/2/np.pi)**2*m*m*x**3*G;return rho/(3*(1.4562e-33)**2*(M*1e9)**2),N,G,T/1e9
    m=10**brentq(lambda y:share(10**y)[0]-Om,-16,2);return (m,)+share(m)[1:]
if __name__=='__main__':
    print('check, constant weight, growth rate 1e14 GeV: see yardstick_burst.py, 6.9e-6 eV');out={}
    o,ne,b,H,s,C=path(90.,None);R0=12*H0**2*.6826
    print('1. weight term kappa R u^2: turning during the burst / turning of empty space today = %.0e -> weight then / weight today = %.0e, as long as the other terms are not reached'%(12*H(25)**2/R0,np.sqrt(12*H(25)**2/R0)))
    print('   coupling needed for 0.0074 eV today, kappa = 1: g = %.0e (must stay below about 1); below 1 only for kappa > %.0e'%(.0074/np.sqrt(2*R0)/1e9,(.0074e-9)**2/(2*R0)))
    print('2. one wave followed through the burst (mixed piece 90): amplitude at the end / (k H / 2 pi m at the exit), and frozen after 3 steps?');[print('   leaves %2d steps before the end: %.3f, %.3f'%((n,)+lengthwise(90.,n))) for n in(45,24,12)]
    print('3. weight today for the measured amount, if W is the twist itself (weight^2 = 6 g^2 M^2 (1+b^2))')
    for e in(80.,90.,105.,140.,1e3,1e4,1e6):
        for T in(1e10,1e11):
            m,N,G,Ts=weight(e,T);out['%g %g'%(e,T)]=dict(m=m,exit=N,gain=G,g=m*1e-9/np.sqrt(6*(1+e*e))/M);print('   mixed piece %8g, heat %.0e: weight grows after exit (squared) %.3g -> %.2e eV | leaves %.1f steps before the end, begins to swing at %.0f GeV | g = %.1e'%(e,T,G,m,N,Ts,out['%g %g'%(e,T)]['g']))
    json.dump(out,open('dark_weight.json','w'),indent=1)
