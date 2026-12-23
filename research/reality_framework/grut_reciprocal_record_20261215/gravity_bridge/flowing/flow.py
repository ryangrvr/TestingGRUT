"""python flow.py scratch run|score. Twenty minutes on four cores. Cases, seeds and gates are fixed in TEST.md."""
import json,subprocess,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from frozen import *
here=Path(__file__).resolve().parent;I,W0,R=1.7,6.2,1.8;ROOT=2**.5
base=dict(w0=W0,Rw=R,Ru=1.8,block=1,tau=.02,B=.3,A=1.4,Ra=2.2,noise=.15,start='random',warm=8)
shape=dict(rest=(0,0),uniform=(0,1.),wave=(1,ROOT))
def cases():
    c={}
    for side,lam,reps in((4,.1,3),(4,.03,3),(4,.3,3),(5,.1,4)):
        for s,(w,t) in shape.items():
            for r in range(reps):c[f'flow_{side}_{lam}_{s}_{r}']=dict(base,side=side,lam=lam,wave=w,t=t,walkers=130,blocks=24 if side==4 else 20)
    for s,(w,t) in shape.items():
        for r in range(2):c[f'crystal_4_0.0005_{s}_{r}']=dict(base,side=4,lam=.0005,wave=w,t=t,walkers=130,blocks=16,noise=0,start='cubic')
    for r in range(3):c[f'half_4_0.1_wave_{r}']=dict(base,side=4,lam=.1,wave=1,t=ROOT,tau=.01,walkers=130,blocks=16)
    c['free_3_0.3_wave_0']=dict(base,side=3,lam=.3,wave=1,t=ROOT,walkers=300,blocks=24,w0=0,A=0,B=.5)
    live=dict(base,live=1,wall=1,warm=20,blocks=30)
    c['live_3_0.1_0']=dict(live,side=3,lam=.1,walkers=300);c['live_4_0.1_0']=dict(live,side=4,lam=.1,walkers=150)
    for side in(3,4):c[f'live_{side}_pinned_0']=dict(live,side=side,lam=0,B=0,noise=0,start='cubic',walkers=300 if side==3 else 150)
    for side,n in((3,300),(4,130),(5,130)):
        for r in range(2):c[f'spectrum_{side}_0.1_{r}']=dict(base,side=side,lam=.1,block=2,walkers=n,blocks=12 if side<5 else 8)
    for i,k in enumerate(c):c[k]['seed']=26122300+i
    return c
def go(a):
    w,k,j=a;f=w/f'{k}.txt'
    if not f.exists():
        o=subprocess.run([w/'liquid']+[f'{x}={y}' for x,y in j.items()],capture_output=True,text=True);assert o.returncode==0 and len(o.stdout.splitlines())==j['blocks'],(k,o.stderr);f.write_text(o.stdout)
    return k
def pool(w,p):# mean over blocks and runs, error from fifths of each run
    m=[];
    for f in sorted(w.glob(p+'_[0-9].txt')):
        e=np.loadtxt(f)[:,1];q=len(e)//5;m+=[e[len(e)-(i+1)*q:len(e)-i*q].mean() for i in range(5)]
    m=np.array(m);return m.mean(),m.std(ddof=1)/len(m)**.5
def score(w):
    y={n:cubic(n) for n in(3,4,5)};pin={n:dict(uniform=zero(y[n],n,1,W0,R)-zero(y[n],n,0,W0,R),wave=zerow(y[n],n,ROOT,W0,R)-zerow(y[n],n,0,W0,R)) for n in(4,5)}
    out=dict(pinned={str(n):p for n,p in pin.items()},cost={},limits={});g={}
    for p in('flow_4_0.1','flow_4_0.03','flow_4_0.3','flow_5_0.1','crystal_4_0.0005'):
        a,b=pool(w,p+'_rest');out['cost'][p]=dict(rest=a)
        for s in('uniform','wave'):
            c,d=pool(w,f'{p}_{s}');e=(b*b+d*d)**.5;out['cost'][p][s]=dict(cost=c-a,error=e,of_pinned=(c-a)/pin[int(p.split('_')[1])][s])
    flows=[p for p in out['cost'] if p[0]=='f']
    for s in('uniform','wave'):
        v={p:(abs(out['cost'][p][s]['cost'])+2*out['cost'][p][s]['error'])/pin[int(p.split('_')[1])][s] for p in flows};g[s+'_is_free']=dict(passed=max(v.values())<=.10,largest_with_two_errors=v)
        q=[(out['cost'][p][s]['cost'],out['cost'][p][s]['error']) for p in('flow_4_0.1','flow_5_0.1')];n=sum(1/e**2 for _,e in q);m=sum(c/e**2 for c,e in q)/n;out['limits'][s]=dict(cost=m,error=n**-.5,gap_below=(2*max(0,m+2*n**-.5)/I)**.5,pinned_gap=(2*pin[5][s]/I)**.5)
    v=[out['cost']['crystal_4_0.0005'][s]['of_pinned'] for s in('uniform','wave')];g['crystal_still_pays']=dict(passed=min(v)>=.5,of_pinned=v)
    r=np.random.default_rng(26122399);d=np.array([[zero(z,6,1,W0,R)-(e:=zero(z,6,0,W0,R)),zerow(z,6,ROOT,W0,R)-e,(zero(z,6,.05,W0,R)-zero(z,6,-.05,W0,R))/.1*216**.5] for z in(r.random((216,3)) for _ in range(80))])
    out['random_frozen']=dict(uniform=d[:,0].mean(),wave=d[:,1].mean(),error=(d[:,:2].std(0)/80**.5).tolist(),force=d[:,2].std())
    g['random_frozen_is_free_but_pushes']=dict(passed=bool(abs(d[:,0].mean())<=.05*pin[5]['uniform'] and abs(d[:,1].mean())<=.05*pin[5]['wave'] and .25<=d[:,2].std()<=.45))
    v={k:float(np.loadtxt(w/f'live_{k}_0.txt')[-15:,6].mean()) for k in('3_0.1','4_0.1','3_pinned','4_pinned')};g['moving_shear_is_free']=dict(passed=v['3_0.1']>=3*v['3_pinned'] and v['4_0.1']>=3*v['4_pinned'],mean_square=v)
    f={n:1/(2*I*np.mean([np.loadtxt(w/f'spectrum_{n}_0.1_{q}.txt')[:,15].mean() for q in(0,1)])) for n in(3,4,5)};g['tensor_waves_soften']=dict(passed=f[5]/f[3]<=.8,frequency_bound={str(n):x for n,x in f.items()},over_wavenumber={str(n):x*n/2/np.pi for n,x in f.items()},ratio=f[5]/f[3])
    a,b=pool(w,'flow_4_0.1_wave');c,d=pool(w,'half_4_0.1_wave');g['step']=dict(passed=abs(a-c)<=max(.01,3*np.hypot(b,d)),change=c-a,error=float(np.hypot(b,d)))
    a,b=pool(w,'free_3_0.3_wave');g['free_sites_cost_nothing']=dict(passed=abs(a)<=max(.01,3*b),energy=a,error=b)
    out['gates']=g;out['speed_change_of_long_waves']=[x/(.5*I*(2*np.pi/5)**2) for x in(out['cost']['flow_5_0.1']['wave']['cost'],out['cost']['flow_5_0.1']['wave']['error'])]
    (here/'flow.json').write_text(json.dumps(out,indent=1,default=float)+'\n')
    for k,v in g.items():print(k,'PASS' if v['passed'] else 'FAIL',{a:b for a,b in v.items() if a!='passed'})
    for k in('cost','limits','random_frozen','speed_change_of_long_waves'):print(k,json.dumps(out[k],default=float))
if __name__=='__main__':
    w=Path(sys.argv[1]);w.mkdir(parents=True,exist_ok=True)
    if sys.argv[2]=='run':
        subprocess.run(['g++','-O3','-march=native','-ffast-math','-std=c++17',here/'liquid.cpp','-o',w/'liquid'],check=True)
        C=cases();only=sys.argv[3] if len(sys.argv)>3 else ''
        with ThreadPoolExecutor(4) as p:
            for k in p.map(go,[(w,k,j) for k,j in C.items() if k.startswith(only)]):print(k,flush=True)
    else:score(w)
