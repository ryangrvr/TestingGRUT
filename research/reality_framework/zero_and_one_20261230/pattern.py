"""Can a world that begins with light, mirrored at zero and without a burst, make the pattern in the oldest light?   python pattern.py
Measured: strength 21.0e-10 at waves of k = 0.05 per Mpc, color n = 0.9682 +- 0.0032 (sky alone) or 0.9728 +- 0.0029 (with galaxies), arXiv 2512.10613."""
import json
import numpy as np
from scipy.integrate import solve_ivp
H0=67.66/299792.458;Or=2.4728e-5/.6766**2*(1+.22710731766*3.046);k=.05                  # H0 in 1/Mpc
M=2.435e27/(1.4377e-33*.6766/.6766*67.66/67.4)                                            # reduced Planck mass over H0 (H0 = 1.44e-33 eV)
out={}
# 1. the smallest possible trembling of light and space themselves. v'' + c^2 k^2 v = 0, v = z R, z = 2 sqrt3 a M, a' = H0 sqrt(Or) (all exact in a world of light)
c=3**-.5
def strength(q):                                                                          # q = k/H0; the mirror keeps the wave that is regular at zero: v = sin(c q u) sqrt(2)/sqrt(2 c q)
    return q**3/(2*np.pi**2)*(c*q)/(12*M**2*Or)
s=solve_ivp(lambda u,y:[y[1],-(c*7.)**2*y[0]],(0,.02),[0,1],rtol=1e-11,atol=1e-14);u=s.t[-1];assert abs(s.y[0][-1]/u-1)<.01   # R = v/z tends to a constant for long waves
P=strength(k/H0);n=1+np.log(strength(2*k/H0)/strength(k/H0))/np.log(2);out['trembling']=dict(strength=float(P),color=float(n));print('trembling of light: strength %.1e, color %.2f'%(P,n))
# 2. counting: light comes in pieces, thrown by chance
V=(np.pi/k)**3*(3.0857e24)**3;N=411*V;P=1/N/16;out['counting']=dict(strength=float(P),color=4.);print('counting pieces of light: strength %.1e, color 4'%P)
# 3. nothing outside sets a length: every size alike
for nm,m,e in(('sky alone',.9682,.0032),('with galaxies',.9728,.0029)):
    print('every size alike, color 1: off by %.1f sigma (%s);  36 fields, color 0.958: off by %.1f sigma'%((1-m)/e,nm,(m-.958)/e));out[nm]=dict(alike=(1-m)/e,fields=(m-.958)/e)
# 4. the 36 fields of Turok and Boyle, their formula (13) and (17) again
aY,a2,a3=.0181,.0203,.0189;cb=125/108*aY**2-95/72*a2**2-49/6*a3**2;top=3**2*5**3/(7*(2*np.pi)**4)*(cb/106.25)**2;kP=2*np.pi/(1e-3)*3.0857e22;L=np.log(kP/k)
print('formula (13) read as 3^2 5^3:',top);top2=3*25/(7*(2*np.pi)**4)*(cb/106.25)**2
base=(15*cb/(np.pi**2*106.25))**2/64/(7/(90*(4*np.pi)**2))/36/(2*np.pi**2);print('rebuilt from (12): strength at the smallest size %.2e'%base)
for nm,t in(('their color',.958),('sky alone',.9682),('with galaxies',.9728)):print('   carried to our waves with color',t,': %.1e, measured 2.1e-9'%(base*np.exp((1-t)*L)));out['36 fields '+nm]=float(base*np.exp((1-t)*L))
json.dump(out,open('pattern.json','w'),indent=1)
