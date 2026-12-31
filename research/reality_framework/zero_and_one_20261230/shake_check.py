"""Is the grid right?  1: each wave alone, solved by another program, against the grid.  2: finer steps in time.  3: the count of neutrinos and the weight of the dark thing by my own way.   python shake_check.py"""
import numpy as np
from scipy.integrate import solve_ivp,quad
from shake import start,go,k6
N,L,k,e,tend,kc=32,20.,1.4,90.,24.,4.
rows,_=go(N,k,L=L,tend=tend,kcut=kc,free=True);A,x0,X0,V0=start(e);sm=6*k*e/(1+e*e);c0=np.cosh(k6*x0)
kk=2*np.pi*np.fft.fftfreq(N,L/N);K=np.sqrt(kk[:,None,None]**2+kk[None,:,None]**2+kk[None,None,:]**2).ravel();w=(K>0)&(K<kc);u,n=np.unique(np.round(K[w],9),return_counts=True)
kl2=lambda q:q*q                                                    # the grid has (2 sin(k dx/2)/dx)^2 instead of k^2 in each direction: average over directions below
sn=(2*np.sin(kk*L/N/2)/(L/N))**2;Kg=np.sqrt(sn[:,None,None]+sn[None,:,None]+sn[None,None,:]).ravel()[w];Kc=K[w];gr={}
for a,b in zip(np.round(Kc,9),Kg):gr.setdefault(a,[]).append(b)
ts=np.arange(0,tend+.5,2.);tot=np.zeros(len(ts))
def f(t,y,q):
    x,v,a=y[:3];U=A*(np.sinh(k6*(x+x0))-e)**2;H=np.sqrt((v*v/2+U)/3);Y=np.cosh(k6*(x+x0))/c0;b=np.sinh(k6*(x+x0));Yd=k6*np.sinh(k6*(x+x0))/c0*v;h,p=y[3:5],y[5:7]
    return np.concatenate([[v,-3*H*v-2*A*(b-e)*k6*c0*Y,a*H],p,-(3*H+Yd/Y)*p-(q*q/a/a+.5*sm*(e-b))*h])
Y0=np.cosh(k6*(X0+x0))/c0;m2=.5*sm*(e-np.sinh(k6*(X0+x0)))
for q,cnt in zip(u,n):
    g=np.sqrt(np.mean(np.square(gr[q])));om=np.sqrt(q*q+m2);s=solve_ivp(f,(0,tend),[X0,V0,1.,1/np.sqrt(2*om*Y0),0.,0.,np.sqrt(om/2/Y0)],args=(g,),t_eval=ts,rtol=1e-8,atol=1e-10);tot+=cnt*(s.y[3]**2+s.y[4]**2)*np.cosh(k6*(s.y[0]+x0))/c0/L**3
print('1. strength of the Higgs relation without meetings: grid against single waves (ratio), every 2 beats (1 beat = 1/weight, a full swing is 6.3):',' '.join('%.3f'%(rows[int(t),6]/np.sqrt(4*z)) for t,z in zip(ts,tot))[::1]);print('   the swing itself, grid / alone, largest difference: %.1e of its start'%np.max(np.abs(rows[:int(tend)+1:2,2]-s.y[0])/abs(X0)))
for d in(.0625,.03125):o,_=go(N,k,L=L,tend=tend,kcut=kc,free=True,dt=d);print('2. step in time %.4f: strength at the end %.4f, room %.4f'%(d,o[-1,6],o[-1,1]))
print('3. kinds of neutrinos: a share x of the heat that goes into the dark wave counts as 43/7 (10.75/106.75)^(1/3) = %.3f x'%(43/7*(10.75/106.75)**(1/3)));[print('   k %.2f: %.3f'%(q,3.044+43/7*(10.75/106.75)**(1/3)/(1-6*q)**2)) for q in(1.,1.14,1.2,1.3,1.4,1.45,1.5,1.65)]
print('   for the share of the parts of matter (helium), in units of the measured spread 0.07 from 2.99: lower edge for 3.13: k = %.3f'%((1+np.sqrt(43/7*(10.75/106.75)**(1/3)/(3.13-3.044)))/6))
print('   dark weight: amount ~ m^(1/2) (m now / m then)^2, so 7.4e-3 eV with constant weight becomes 7.4e-3 / (growth of weight^2)^2 = %.1e eV for a growth of 1870'%(7.4e-3/1870**2))
