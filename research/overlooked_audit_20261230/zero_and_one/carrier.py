"""The stuff of the burst, if it is a plain field. The repaired law u' = 2(y - y^2), y = u^2, is exactly a field f with f' = 2u (Planck mass 1), and then
  u = 1/sqrt(1 + exp(-2f)),   V/V0 = (1-u)/(1+u) * (1 - 2u^2/3)
No light during the burst. Light is made from the field at some time after it. python carrier.py      a minute"""
import json,sys
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
A=2.1e-9;GEV=1/2.435e18
T=lambda u:(1-u)/(1+u)                       # density over the first one
# N as a function of u: dN = du / (2u^2(1-u^2))  ->  N = -1/(2u) + atanh(u)/2
N_=lambda u:-1/(2*u)+np.arctanh(u)/2
end=2**-.5                                    # the growth stops speeding up: 2u^2 = 1
def u_at(n):return brentq(lambda u:N_(end)-N_(u)-n,1e-4,end*(1-1e-15))   # n steps before that
late=(1-0.)*np.exp(4*N_(1-1e-7))*T(1-1e-7)    # T -> late * exp(-4N): the field alone thins out like light
def steps(H,k=.05,g=106.75):                  # steps between a wave crossing the edge and the end of the burst, from the later history. When light is made does not enter, only g
    ph=k/3.0857e22*1.97327e-16*GEV;T0=2.7255*8.617333e-14*GEV
    def f(n):
        u=u_at(n);ri=3*H*H/T(u);a=(np.pi**2/30*g*(3.91/g)**(4/3)*T0**4/(ri*late))**.25   # a at N=0
        return np.log(ph)-np.log(a*np.exp(N_(u))*H)
    return brentq(f,30,70)
def power(n,shift=0.,start=100.,tensor=False):# exact waves from the smallest trembling: a wave that crosses `shift` later, strength in units of H*^2
    us=u_at(n);Ns=N_(us)+shift;L=np.log(start);s0=brentq(lambda s:N_(s)-(Ns-L),1e-4,.9);sc=brentq(lambda s:N_(s)-Ns,1e-4,.9);H=lambda u:np.sqrt(T(u)/T(us));kk=np.exp(Ns)*H(sc)
    z=lambda u:1. if tensor else 2*u          # f'
    def f(N,y):
        u=y[4];e=2*u*u;d=0 if tensor else 4*u*(1-u*u);q=(kk/np.exp(N)/H(u))**2;return[y[1],-(3-e+d)*y[1]-q*y[0],y[3],-(3-e+d)*y[3]-q*y[2],2*u*u*(1-u*u)]
    N0=Ns-L;u0=s0;q=kk/np.exp(N0)/H(u0);c=1/(np.exp(N0)*z(u0)*(2*kk)**.5);d=0 if tensor else 2*u0*(1-u0*u0)
    r=solve_ivp(f,(N0,Ns+9),[c,-c*(1+d),c/q,-c*q-c/q*(1+d),u0],rtol=1e-11,atol=1e-16,method='DOP853').y[:,-1]   # a wave going out, with its first correction
    return kk**3/(2*np.pi**2)*(r[0]**2+r[2]**2)*(8 if tensor else 1),np.log(kk)      # tensor: both shapes
def sky(n,start=100.):
    h=.4;P=[power(n,s,start) for s in(-h,0,h)];l=[np.log(p[0]) for p in P];k=[p[1] for p in P];a=(l[2]-l[0])/(k[2]-k[0]);b=2*((l[2]-l[1])/(k[2]-k[1])-(l[1]-l[0])/(k[1]-k[0]))/(k[2]-k[0]);return P[1][0],1+a,power(n,0,start,True)[0]/P[1][0],b
if __name__=='__main__':
    f=np.linspace(-8,8,9);u=(1+np.exp(-2*f))**-.5;e=1e-5;V=lambda f:(lambda u:T(u)*(1-2*u*u/3))((1+np.exp(-2*f))**-.5);dV=(V(f+e)-V(f-e))/2/e
    print('field equation f"(N) + (3-eps) f\' + V\'/H^2 = 0 holds to %.0e'%abs(4*u*u*(1-u*u)+(3-2*u*u)*2*u+3*dV/T(u)).max(),' (H^2 = T/3)')
    H=1e-5
    for _ in range(12):n=steps(H);P=sky(n)[0];H=(A/P)**.5
    print('where a wave is started does not matter:',{s:[round(float(x),6) for x in sky(n,s)[1:3]] for s in(50.,200.,800.)})
    p,c,r,run=sky(n);O=dict(steps=n,H_in_planck_masses=H,first_density_GeV=(3*H*H/T(u_at(n)))**.25/GEV,color=c,ripples=r,color_changes=run)
    print({k:float(f'{v:.5g}') for k,v in O.items()});B={}
    for g,w in((106.75,'as many kinds as we know'),(10.75,'light made as late as allowed')):m=steps(H,g=g);x=sky(m);B[w]=dict(steps=m,color=x[1],ripples=x[2]);print(w,': steps %.2f color %.4f ripples %.5f'%(m,x[1],x[2]))
    for a,(m,s) in dict(sky_alone=(.9682,.0032),with_galaxies=(.9728,.0029)).items():print('against',a,': %.1f sigma'%((c-m)/s))
    y=u_at(n)**2;print('at that time the share y is %.1e. If it were light: heat over edge %.0f. As motion of the field it is no heat at all'%(y,(30*3*H*H*y/np.pi**2/106.75)**.25/H))
    share=(106.75/2)*(3.91/106.75)**(4/3);print('a part d of the field that never turns to light counts as %.2f d further kinds of neutrino. Less than 0.3 allowed: d below %.2f'%(8/7*(11/4)**(4/3)*share,.3/(8/7*(11/4)**(4/3)*share)))
    json.dump(dict(O,**B),open('carrier.json','w'),indent=1,default=float)
