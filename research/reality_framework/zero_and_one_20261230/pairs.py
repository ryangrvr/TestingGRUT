"""A balanced start: as many +1 as -1, every + may meet every -. Does it stop, does it shine, and what pattern does it leave?   python pairs.py"""
import json
import numpy as np
from scipy.integrate import solve_ivp
out={};rng=np.random.default_rng(4)
# ---- 1. the reviewer's theorem ----------------------------------------------------------------------
worst=0
for _ in range(4000):
    k=rng.integers(2,8);n=rng.integers(-9,10,k);n[-1]-=n.sum();c=0;e=(n*n).sum()/2
    while n.any():
        d=n[:,None]-n[None]-1;I,J=np.where(d>0)
        assert len(I)>0
        q=rng.integers(len(I));n[I[q]]-=1;n[J[q]]+=1;f=(n*n).sum()/2;assert f<=e-1;e=f;c+=1
    worst=max(worst,c)
print('4000 balanced starts, 2 to 7 kinds, steps down in any order: all end at zero, longest way',worst)
best=lambda n:[max(n[i]-n[j],n[j]-n[i])-1 for i,j in((0,1),(0,2),(1,2))]
for n in((7,7,-14),(11,2,-13)):print(n,'energy',sum(x*x for x in n)/2,'best drops',best(n))
# ---- 2. the pattern of many kinds ---------------------------------------------------------------------
# Walls that share no kind do not feel each other. While the burst lasts, one kind is hit less than once in a growth time, so walls are
# not used up: hits at a place are Poisson, C = (4 pi/3) G/H^4 per step of growth, G = (channels) x G1, and the strength is 1/C (Cline et al.; here derived).
# energy ~ m, channels ~ m^p. H^4 ~ m^2.  C ~ m^(p-2);  m' = -C;  color - 1 = d ln(1/C)/dN = -(2-p)/((3-p) N)
A=2.1e-9;C=1/A;out['hits per growth-step']=C;print('hits per growth-step %.1e'%C)
col=lambda p,N:1-(2-p)/((3-p)*N)
def sim(p,N,h=1e-3):                                    # the same from the equation, no formula for the color
    m=[1.];c=1/((3-p)*N)                                 # m' = -c m^(p-2) in units of the first m
    f=lambda x,y:-c*y**(p-2);s=solve_ivp(f,(0,.2),[1.],rtol=1e-12,atol=1e-14,t_eval=[0,.1,.2]).y[0];return 1+(p-2)*-1*(np.log(s[2])-np.log(s[0]))/.2
for p in(2,1.5,1,0):print('channels ~ m^%.1f: color %.5f with 55 steps left (from the equation %.5f)'%(p,col(p,55),sim(p,55)))
for t,e in((.0318,.0032),(.0272,.0029)):print('   color 1 is off by %.1f sigma'%(t/e))
scale=lambda N:1e16*np.exp(N-55.5)
for t in(.0318,.0272):
    N=.5/t;print('one partner each: color %.3f needs %.1f steps left, energy scale %.2g GeV'%(1-t,N,scale(N)));out[f'one partner, color {1-t:.4f}']=[N,float(scale(N))]
Nmin=55.5+np.log(1e-2/1e16)
for t,nm in((.0318,'middle'),(.0272-2*.0029,'at the edge')):q=t*Nmin;print('hotter than 10 MeV at the end (%.1f steps at least): channels at most ~ m^%.2f (%s)'%(Nmin,(2-3*q)/(1-q),nm))
print('kinds needed: all with all %.0e, one partner each %.0e'%(2*C*55,2*C*2*15.7));out['kinds']=[2*C*55,2*C*2*15.7]
# ---- 3. does it end? the balance of all kinds, light cone and all ------------------------------------------
c=.1                                                     # energy given off per growth-step in the burst, as a share of the first energy
def f(x,y):                                              # conformal time; a, r, K0..K3: K3 counts the bubbles that could have reached a place
    a,r,K0,K1,K2,K3=y;u=np.exp(-c*K3);H=np.sqrt(u+r);return[a*a*H,-4*a*H*r+c*3*K2*u,a**4*u,K0,2*K1,3*K2]
s=solve_ivp(f,(0,400),[1,c/4,1/3,1/6,1/3,0],rtol=1e-9,atol=1e-14,method='LSODA',dense_output=False,events=[lambda x,y:np.log(y[0])-20]);a,r,K3=s.y[0],s.y[1],s.y[5];u=np.exp(-c*K3);N=np.log(a);y=r/(u+r);end=np.interp(.5,y,N)
print('the burst ends after %.2f steps of growth; then 99%% light after %.2f more, 99.99%% after %.2f'%(end,np.interp(.99,y,N)-end,np.interp(.9999,y,N)-end));out['after the end']=[float(np.interp(v,y,N)-end) for v in(.99,.9999)]
i=np.searchsorted(N,end+6);print('left in steps, six growth-steps after the end: %.1e of everything'%(u[i]/(u[i]+r[i])))
json.dump(out,open('pairs.json','w'),indent=1)
