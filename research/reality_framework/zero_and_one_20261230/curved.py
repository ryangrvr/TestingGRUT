"""Finite worlds that are bent like a sphere: can one be small enough?   python curved.py
Only two families can come into question (see SIZE.md): the turns of the cube or of the icosahedron, times m steps along the fibre."""
import itertools,json,sys
import numpy as np
from scipy.spatial import ConvexHull
from scipy.optimize import minimize
from reach import world
w=world();REACH=w['all'];SKY=.985*2*w['sky'];H=299792.458/67.66/1000*3.261563777
def mul(a,b):
    a0,a1,a2,a3=np.moveaxis(np.asarray(a),-1,0);b0,b1,b2,b3=np.moveaxis(np.asarray(b),-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],-1)
def group(gen):
    G=[np.array([1.,0,0,0])]
    while True:
        P=np.array(G);N=np.concatenate([mul(P,g) for g in gen]);new=[]
        for x in N:
            if np.min(np.linalg.norm(P-x,axis=1))>1e-6 and all(np.linalg.norm(y-x)>1e-6 for y in new):new.append(x)
        if not new:return P
        G+=new
f=(1+5**.5)/2
ICO=group([np.array([.5,.5,.5,.5]),np.array([f/2,1/(2*f),.5,0])]);CUBE=group([np.array([.5,.5,.5,.5]),np.array([1,1,0,0])/2**.5])
assert len(ICO)==120 and len(CUBE)==48
def orbit(G,m,x):
    t=2*np.pi*np.arange(m)/m;R=np.stack([np.cos(t),np.sin(t),0*t,0*t],-1);p=mul(G[:,None],x[None,None]);return mul(p,R[None]).reshape(-1,4)
def farthest(P):h=ConvexHull(P);return float(np.arccos(np.clip(-h.equations[:,-1].max()*1.0,-1,1)))
def nearest(P,x):d=np.sort(P@x)[::-1];return float(np.arccos(np.clip(d[1],-1,1)))
if __name__=='__main__':
    out=[]
    for name,G,ms in(('icosahedron',ICO,[7,11,13,17,19]),('cube',CUBE,[7,11,13,17,19,23])):
        for m in ms:
            rng=np.random.default_rng(m);u=lambda p:p/np.linalg.norm(p);far=[];near=[]
            for s in range(4):
                a=minimize(lambda p:farthest(orbit(G,m,u(p))),rng.normal(size=4),method='Nelder-Mead',options=dict(maxfev=90));far.append(a.fun)
                b=minimize(lambda p:-nearest(orbit(G,m,u(p)),u(p)),rng.normal(size=4),method='Nelder-Mead',options=dict(maxfev=400));near.append(-b.fun)
            F,N=min(far),max(near);lo,hi=SKY/N,REACH/F                                # radius of the bend must lie between
            r=dict(family=name,m=m,order=len(G)*m,far=F,near=N,ratio=F/N,radius_from=lo,radius_to=hi,curvature_at_least=(H/hi)**2,possible=bool(lo<=hi and (H/hi)**2<.0031));out.append(r)
            print({k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()},flush=True)
    json.dump(out,open('curved.json','w'),indent=1)
