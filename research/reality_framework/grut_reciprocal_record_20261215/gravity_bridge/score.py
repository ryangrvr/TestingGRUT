"""Compute everything and assign the verdicts of TEST.md. About a minute with four processes."""
import json,sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from banks import pair,slope,coherent,additive
from shear import *
import eight
here=Path(__file__).resolve().parent;SUM=5/17;PUMPS=[128,1024,10**4,10**5,10**6,10**8,10**10,10**12,10**13,10**14,10**15]
def job(j):
    f,a=j;return dict(pair=lambda:pair(16,a),slope=lambda:slope(16,a),curv=lambda:[curvature(a,s) for s in('plus','cross')],eight=lambda:list(map(float,eight.exact(a))))[f]()
def speed():
    rng=np.random.default_rng(20261222);bad=0
    for n in range(400):
        a=rng.normal(size=(3,3))*.4;a=(a+a.T)/2
        if n%2:a=np.diag(np.diag(a))
        a-=EYE*np.trace(a)/3;w,U=np.linalg.eigh(a);q=(U*np.exp(w))@U.T;d=2*np.sin(rng.uniform(-np.pi,np.pi,3)/2)
        x,leak=waves(q,d);bad=max(bad,leak,np.abs(x/(d@np.linalg.inv(q)@d)-1).max())
    return float(bad)
if __name__=='__main__':
    J=[('eight',4),('eight',3)]+[('pair',p) for p in PUMPS[::-1]]+[('slope',p) for p in(256,10**15)]+[('curv',L) for L in(4,8,16,32,0)]
    with ProcessPoolExecutor(4) as p:out=dict(zip(map(str,J),p.map(job,J)))
    g=lambda f,a:out[str((f,a))];G={}
    def gate(k,ok,**d):G[k]=dict(passed=bool(ok),**d)
    P=[g('pair',p) for p in PUMPS];sums=[coherent(16,p)[1] for p in PUMPS];floor={L:gap(g('curv',L)[0]) for L in(4,8,16,32,0)};big=coherent(16,10**15)[0]
    whole=float(np.hypot(big,floor[32]))
    gate('1a_share_kept',max(abs(s/SUM-1) for s in sums)<.1,sums=sums,note='the local kinetic term does not contain the wave number')
    gate('1b_no_uniform_gap',whole<.05,combined=whole,banks=big,floor=floor[32])
    G['gate_1']=dict(passed=G['1a_share_kept']['passed'] and G['1b_no_uniform_gap']['passed'])
    gate('banks_close',P[-1]['gap']<.05,exact_pair_gap=P[-1]['gap'])
    r=[p['gap']/p['limit_law']-1 for p in P if p['pump']>=10**12];s=[g('slope',256),g('slope',10**15)]
    gate('banks_close_slowly',max(map(abs,r))<.1 and -.15<s[1]<-.05,error_of_limit_law=r,local_power=s)
    gate('floor_does_not_shrink',max(abs(floor[L]/floor[0]-1) for L in(16,32))<.01,floor={str(k or 'infinite'):v for k,v in floor.items()})
    e3,e4=[np.diff(g('eight',n))[0] for n in(3,4)];c=float(np.diff(eight.clamped())[0]);h=gap(curvature(2))
    gate('floor_is_real',abs(e4/h-1)<.05 and abs(e4/e3-1)<.005,exact=[float(e3),float(e4)],clamped=c,estimate=h)
    gate('axes_are_the_cause',abs(curvature(32,only='z'))<1e-12,curvature=curvature(32,only='z'))
    b=speed();gate('speed_law',b<1e-10,largest_error=b)
    a=additive(16,128);d=differenced_sum(16);gate('old_failures_return',abs(a-.152112)<1e-5 and abs(d-.0448)<1e-4,additive_gap=a,differenced_sum=d)
    extra=dict(cross_floor={str(L or 'infinite'):gap(g('curv',L)[1]) for L in(4,8,16,32,0)},floor_with_two_photon_waves=gap(g('curv',0)[0],2),lowest_wave={str(L):2*np.sin(np.pi/L) for L in(4,8,16,32)},
        mean_field_bank_gap={str(p):coherent(16,p)[0] for p in PUMPS})
    (here/'scores.json').write_text(json.dumps(dict(gates=G,pairs=P,**extra),indent=1)+'\n')
    for k,v in G.items():print(k,'PASS' if v['passed'] else 'FAIL',{a:b for a,b in v.items() if a!='passed'})
