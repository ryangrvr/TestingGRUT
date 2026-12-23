"""Does a world keep pace without a clock?
python inside.py scratch check | run | score      (score writes inside.json here; run needs about 15 minutes on four cores)"""
import sys,os,json,subprocess
import numpy as np
from concurrent.futures import ThreadPoolExecutor as Pool
import brute
HERE=os.path.dirname(os.path.abspath(__file__));OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];QUICK=os.environ.get('QUICK');os.makedirs(OUT,exist_ok=True);NS=(1000,2000,4000,8000)
def build():
    for d in(2,3,4):subprocess.run(['g++','-O3','-march=native','-std=c++17',f'-DD={d}','-o',f'{OUT}/write{d}',f'{HERE}/write.cpp'],check=True)
SMALL=(('no pace',2,6,.3,2.2,0,(0,1,1)),('no pace',3,6,.5,2.6,0,(0,1,1)),('fair lot',2,6,.3,1.2,1,(0,1,1)),('fair lot',3,6,.5,.9,1,(0,1,1)),('fair lot',4,7,.5,.9,1,(0,1,1)),('link clock',2,6,.3,1.9,0,(1,3,1)),('link clock',3,6,.5,2.,0,(1,3,1)))# most sites, a, c, clock, link clock
def plan():
    J=[];s=27124200
    def add(name,n,c,w,w0,thin=0,**k):
        nonlocal s;s+=1;w,w0=(max(80,w//200),max(80,w0//200)) if QUICK else (w,w0)
        if thin:k.update(long=min(1500,w0//5),longka=2)
        J.append((f'{name}_{n}_'+('long' if thin else 'fat'),dict(k,target=n,ka=-4,kc=c,warm=w0,sweeps=w,every=max(1,w//(40 if QUICK else 120)),src=3,steps=110,seed=s)))
    for n,w,w0 in((8000,30000,12000),(4000,40000,12000),(2000,50000,12000),(1000,60000,12000)):
        for t in(0,1):add('fair',n,-.2,w,w0,t,clock=1)
    for n,w,w0 in((8000,16000,10000),(4000,24000,12000),(2000,40000,15000),(1000,60000,20000)):
        for t in(0,1):add('link',n,.5,w,w0,t,pace=1,form=3,most=1)
    for n,w in((8000,3000),(4000,4000),(2000,6000),(1000,10000)):add('none',n,1.55,w,w)
    return J
def go(j):
    with open(f'{OUT}/{j[0]}.jsonl','w') as o,open(f'{OUT}/{j[0]}.err','w') as e:return j[0],subprocess.run([f'{OUT}/write3']+[f'{a}={b}' for a,b in j[1].items()],stdout=o,stderr=e).returncode
# ---- readings. All of them use only who writes and who reads. A cell's time is halfway between its earliest and latest place, counted along chains of writing
def read(name):
    r=[x for x in map(json.loads,open(f'{OUT}/{name}.jsonl')) if not x['warm']];m=lambda f:float(np.mean([f(x) for x in r]));T=[x['inner'][0] for x in r];h=len(T)//2
    return dict(cells=m(lambda x:x['N']),chain=m(lambda x:x['span']),duration=float(np.mean(T)),halves=[float(np.mean(T[:h])),float(np.mean(T[h:]))],space=m(lambda x:x['inner'][1]),renewal=m(lambda x:x['span']*x['inner'][1]/x['N']),spread_of_present=m(lambda x:x['inner'][2]),lag=[m(lambda x:x['lag'][0]),max(x['lag'][1] for x in r)],distance=m(lambda x:x['mean']),hub=m(lambda x:x['hub']),sites=m(lambda x:x['N0']/x['N']),loops_per_try=r[-1]['loops']/r[-1]['tried'])
def growth(R,key,f):x=[R[f'{key[0]}_{n}_{key[1]}'] for n in NS];return float(np.polyfit(np.log([a['cells'] for a in x]),np.log([a[f] for a in x]),1)[0])
def exact():
    E=[]
    for name,D,n,a,c,clock,cost in SMALL:brute.COST=cost;E+=[dict(x,D=D,rule=name) for x in brute.compare(D,n,a,c,f'{OUT}/write{D}',clock)[1]]
    return E
def score():
    R={j[0]:read(j[0]) for j in plan()};E=exact();W=(('none','fat'),('fair','fat'),('fair','long'),('link','fat'),('link','long'));S={'_'.join(k):{f:growth(R,k,f) for f in('chain','duration','space','renewal','distance','hub')} for k in W};G={}
    both=lambda k,l:all(abs(np.log(R[f'{k}_{n}_fat']['duration']/R[f'{k}_{n}_long']['duration']))<l for n in NS)
    G['1 the engine matches brute-force counts for all three rules: 14 ratios, each within 4 standard errors or 1%']=len(E)==14 and all(abs(x['measured']-x['exact'])<max(4*x['error'],.01*x['exact']) for x in E)
    G['2 no pace: the steps needed to renew space grow faster than N^0.3']=S['none_fat']['renewal']>.3
    G['3 fair lot: the steps needed to renew space grow more slowly than N^0.15, from both starts']=max(S['fair_fat']['renewal'],S['fair_long']['renewal'])<.15
    G['4 link clock: the same']=max(S['link_fat']['renewal'],S['link_long']['renewal'])<.15
    G['5 fair lot: duration grows as N^(1/3) and space as N^(2/3), each within 0.1, from both starts']=all(abs(S[k]['duration']-1/3)<.1 and abs(S[k]['space']-2/3)<.1 for k in('fair_fat','fair_long'))
    G['6 fair lot: fat and long starts agree within 15% in duration at every size']=both('fair',.15)
    G['7 link clock: neither a thread nor all at once. Duration and space both grow with a power between 0.25 and 0.75, from both starts']=all(.25<S[k][f]<.75 for k in('link_fat','link_long') for f in('duration','space'))
    G['8 fair lot and link clock: the busiest site has lost at least a quarter of its share by 8,000 cells, from both starts']=all(R[f'{k}_8000_{t}']['hub']<.75*R[f'{k}_1000_{t}']['hub'] for k in('fair','link') for t in('fat','long'))
    P={'link clock: duration grows as with the fair lot, within 0.1':all(abs(S[f'link_{t}']['duration']-S[f'fair_{t}']['duration'])<.1 for t in('fat','long')),'link clock: fat and long starts agree within 15% in duration at every size':both('link',.15)}
    return dict(gates={k:bool(v) for k,v in G.items()},**{'predicted to fail':{k:bool(v) for k,v in P.items()}},growth=S,exact=E,runs=R)
if __name__=='__main__':
    build()
    if MODE=='check':[print(x) for x in exact()]
    if MODE=='run':
        J=plan();J.sort(key=lambda j:-j[1]['target']*(j[1]['warm']+j[1]['sweeps'])*(2 if 'pace' in j[1] else 1))
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,J) if x[1]])
    if MODE=='score':
        R=score();t=lambda x:float(f'{x:.5g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
        json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{OUT if QUICK else HERE}/inside.json','w'),indent=1)
        for k in('gates','predicted to fail'):print(json.dumps(R[k],indent=1))
