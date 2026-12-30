"""How far can word travel, from the beginning to the end of time?   python reach.py
Everything in comoving billions of light years, today's scale. Flat world with matter, light and constant growth, no earlier inflation."""
import json
import numpy as np
from scipy.integrate import quad
GLY=3.261563777          # billions of light years in 1000 Mpc
def world(H0=67.66,Om=0.3111,Neff=3.046,T=2.7255,zrec=1089.80):
    h=H0/100;Og=2.4728e-5/h**2*(T/2.7255)**4;Or=Og*(1+0.22710731766*Neff);OL=1-Om-Or;c=299792.458/H0/1000*GLY
    f=lambda u:np.exp(u)*np.exp(-2*u)/np.sqrt(Or*np.exp(-4*u)+Om*np.exp(-3*u)+OL)   # da/(a^2 H) with a=e^u
    I=lambda a,b:quad(f,a,b,epsabs=1e-12,epsrel=1e-10,limit=400)[0]*c
    past=I(-60,0);future=I(0,60);sky=I(-np.log(1+zrec),0)
    return dict(past=past,future=future,all=past+future,sky=sky,ratio=(past+future)/(2*sky),length_from_growth=c/(3*np.sqrt(OL)))
if __name__=='__main__':
    w=world();print({k:round(v,4) for k,v in w.items()})
    rng=np.random.default_rng(1);r=[]
    for _ in range(400):                      # Planck 2018 with BAO: H0 = 67.66 +- 0.42, Om h^2 = 0.14240 +- 0.00087 (nearly independent of each other's combination Om h^3)
        H=rng.normal(67.66,.42);Om=0.3111+(H-67.66)/.42*(-.0056);r.append(world(H,Om))
    out={k:[float(np.mean([x[k] for x in r])),float(np.std([x[k] for x in r]))] for k in w};print({k:[round(a,4) for a in v] for k,v in out.items()})
    json.dump(dict(best=w,spread=out),open('reach.json','w'),indent=1)
