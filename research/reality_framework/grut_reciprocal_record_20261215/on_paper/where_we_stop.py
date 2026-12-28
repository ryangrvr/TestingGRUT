"""Nothing may depend on where we stop listening. Checks for WHERE_WE_STOP.md. Nothing is fitted. Looked at, not frozen.    python where_we_stop.py     half a minute; writes where_we_stop.json"""
import os,json
HERE=os.path.dirname(os.path.abspath(__file__))
import numpy as np,math
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
K=16*math.pi**2
def beta(t,y):# standard model, two loops. y = gY, g2, g3, yt, lam
    a,b,c,y_,l=y;a2,b2,c2,h=a*a,b*b,c*c,y_*y_
    return [a**3/K*(41/6)+a**3/K**2*(199/18*a2+9/2*b2+44/3*c2-17/6*h),b**3/K*(-19/6)+b**3/K**2*(3/2*a2+35/6*b2+12*c2-3/2*h),c**3/K*(-7)+c**3/K**2*(11/6*a2+9/2*b2-26*c2-2*h),
     y_/K*(9/2*h-17/12*a2-9/4*b2-8*c2)+y_/K**2*(-12*h*h+h*(131/16*a2+225/16*b2+36*c2-12*l)+1187/216*a2*a2-3/4*a2*b2+19/9*a2*c2-23/4*b2*b2+9*b2*c2-108*c2*c2+6*l*l),
     (24*l*l-6*h*h+3/8*(2*b2*b2+(a2+b2)**2)-l*(9*b2+3*a2-12*h))/K+(-312*l**3+36*l*l*(3*b2+a2)-l*(73/8*b2*b2-39/4*a2*b2-629/24*a2*a2)+305/16*b2**3-289/48*b2*b2*a2-559/48*b2*a2*a2-379/48*a2**3-144*l*l*h-3*l*h*h+l*h*(80*c2+45/2*b2+85/6*a2)-32*h*h*c2+30*h**3-8/3*h*h*a2-9/4*h*b2*b2+21/2*h*a2*b2-19/4*h*a2*a2)/K**2]
def start(mt,mh=125.2,as_=.1180):d=mt-173.34;s=(as_-.1184)/.0007;return [.35830+.00011*d,.64779+.00004*d,1.1666+.00314*s-.00046*d,.93690+.00556*d-.00042*s,.12604+.00206*(mh-125.15)-.00004*d]
def path(mt,top=1e30,**k):t0=math.log(mt);return solve_ivp(beta,(t0,math.log(top)),start(mt,**k),rtol=1e-9,atol=1e-12,dense_output=True).sol
V=lambda y:6*y[4]+9/4*y[1]**2+3/4*y[0]**2-6*y[3]**2# how the Higgs mass depends on where one stops
def zero(mt,**k):
    s=path(mt,**k);f=lambda t:V(s(t));T=np.linspace(math.log(mt),math.log(1e30),400);v=np.array([f(x) for x in T]);i=np.nonzero(v[1:]*v[:-1]<0)[0];return [math.exp(brentq(f,T[j],T[j+1])) for j in i]
if __name__=='__main__':
    from fractions import Fraction as F
    R={}
    # 1. the strength of gravity. Each kind counts k; the sum must vanish. One-handed end 1/6, force carrier -2/3, plain field 1/6 - x, which is nothing for x = 1/6
    k=lambda ends,forces:F(ends,6)-F(2*forces,3);R['strength of gravity: what the known kinds add']={'matter, 48':str(k(48,0)),'forces, 12':str(k(0,12)),'together':str(k(48,12)),'without right-handed neutrinos, 45':str(k(45,12)),'four families':str(k(64,12)),'two families':str(k(32,12))}
    G={'SU(3)xSU(2)xU(1), 16 in a family':(12,16),'the same, 15 in a family':(12,15),'one more U(1)':(13,16),'left-right':(15,16),'Pati-Salam':(21,16),'SU(5), 15':(24,15),'SU(5), 16':(24,16),'SO(10)':(45,16),'SU(3)^3':(24,27),'E6':(78,27)};R['families that balance the forces']={n:float(F(4*f,m)) for n,(f,m) in G.items()}
    R['superpartners, smallest model: sum, plain fields counting 0 or 1/6']=[float(F(48+4+12,6)-8),float(F(48+4+12,6)-8+F(2*52,6))]
    # 2. the mass of the Higgs: matter against forces, at the pitch where one stops
    P=1.22e19;y=path(172.57)(math.log(P));m,f=6*y[3]**2,6*y[4]+9/4*y[1]**2+3/4*y[0]**2;R['mass of the Higgs, at the Planck mass']=dict(matter=float(m),forces=float(f),ratio=float(m/f),balance_at_GeV=zero(172.57)[0],top_mass_that_balances=brentq(lambda q:V(path(q)(math.log(P))),160,175),measured_top=[172.57,.29])
    # 3. one more plain field to mend that: how strongly must it hold on to the Higgs, and can it be the dark matter?
    kap=2*float(m-f);sig=lambda c:c*c*.3**2*.938**4/(4*math.pi*125.2**4)*3.894e-28;R['one more plain field']=dict(coupling_needed=kap,scattering_if_it_is_dark_matter_cm2=sig(1/3300.),roughly_allowed_at_1_TeV_cm2=2.2e-48*1000/40)# best limit of LZ, 2410.17036, carried on in proportion to the mass
    json.dump(R,open(f'{HERE}/where_we_stop.json','w'),indent=1);print(json.dumps(R,indent=1))
