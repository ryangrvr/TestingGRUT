"""How things become heavy: the direction of the Higgs relation at all places, as the overload thins out.   python heavy.py"""
import json
import numpy as np
out={}
def run(L,load,n=500,seed=0):
    r=np.random.default_rng(seed);h=r.normal(size=(L,L,L,4));h/=np.linalg.norm(h,axis=-1,keepdims=True);ix=np.indices((L,L,L)).sum(0)%2;M=[]
    for s in range(n):
        for c in(0,1):
            f=sum(np.roll(h,d,a) for a in range(3) for d in(1,-1));m=ix==c
            for _ in range(2):q=h+r.normal(size=h.shape)*min(1.5,load);q/=np.linalg.norm(q,axis=-1,keepdims=True);ok=(r.random((L,L,L))<np.exp(np.clip(((q-h)*f).sum(-1)/load,-50,0)))&m;h[ok]=q[ok]
            f2=(f*f).sum(-1,keepdims=True)+1e-30;g=2*(h*f).sum(-1,keepdims=True)/f2*f-h;h=np.where(m[...,None],g,h)
        if s>=n//2:M.append(np.linalg.norm(h.mean((0,1,2))))
    return float(np.mean(M))
Ls=(6,12);print('load per place | common direction of the relation, with 216 and with 1728 places');t={}
for load in(8.,4.,2.,1.4,1.,.7,.5,.25):v=[run(L,load,300 if L>6 else 500) for L in Ls];t[load]=v;print('   %5.2f | %.3f  %.3f | %s'%(load,*v,'dies out with more places: nothing is heavy' if v[1]<.62*v[0] else 'stays: heavy'));out[str(load)]=v
json.dump(out,open('heavy.json','w'),indent=1)
