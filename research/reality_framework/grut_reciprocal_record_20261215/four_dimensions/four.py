"""Do worlds of four-dimensional cells settle into one extended body?
python four.py scratch start                          is every start reached? prints no durations
python four.py scratch run 16000 | run small          the scored runs
python four.py scratch score                          writes four.json here"""
import sys,os,json,subprocess
import numpy as np
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];QUICK=os.environ.get('QUICK');os.makedirs(OUT,exist_ok=True)
SIZES=(2000,4000,8000,16000)
PRICES={-3:-.62,-8:-.7}# price of sites, and a first guess at the price of cells
GOALS={-3:{2000:(9,17),4000:(11,20),8000:(14,25),16000:(18,30)},-8:{2000:(5.5,12),4000:(7,12),8000:(5.5,11),16000:(7,14)}}# rounds at which stretching stops, for the short and the long start. Worlds lengthen while they are fed to full size
THIN={2000:2,4000:4,8000:8,16000:8}# a start is stretched in a world this many times smaller, and then fed to full size
SWEEPS={2000:(30000,60000),4000:(50000,60000),8000:(90000,40000),16000:(150000,40000)}# to settle, counted from the end of stretching, and to score
def plan():
    J=[];s=27124700
    for a,c in PRICES.items():
        for n in SIZES:
            for t,g in zip(('short','long'),GOALS[a][n]):s+=1;w0,w=(max(40,x//500) for x in SWEEPS[n]) if QUICK else SWEEPS[n];J.append((f'{a}_{n}_{t}',dict(target=n,ka=a,kc=c,clock=1,goal=g,thin=THIN[n],longka=2,warm=w0,sweeps=w,every=max(1,w//(40 if QUICK else 250)),src=2,steps=300,seed=s)))
    return J
def go(j,probe=False):
    k=dict(j[1],probe=1) if probe else j[1]
    with open(f'{OUT}/{j[0]}.jsonl','w') as o,open(f'{OUT}/{j[0]}.err','w') as e:return j[0],subprocess.run([f'{OUT}/write4']+[f'{a}={b}' for a,b in k.items()],stdout=o,stderr=e).returncode
# ---- readings
def tau(x):# integrated correlation, in units of the spacing between readings
    x=np.array(x)-np.mean(x);n=len(x);v=(x*x).mean();s=1.
    for k in range(1,n//2):
        s+=2*(x[:-k]*x[k:]).mean()/v
        if k>5*s:break
    return max(s,1.)
def read(name,n):# every duration, space and distance is carried from the cells the world really held to the target number, as N^(1/4), N^(3/4) and N^(1/4)
    r=list(map(json.loads,open(f'{OUT}/{name}.jsonl')));first=[x for x in r if x['warm']][1:3];began=float(np.mean([x['time'][1]*(n/x['N'])**.25 for x in first]));r=[x for x in r if not x['warm']];z=lambda f:np.array([f(x) for x in r],float);N=z(lambda x:x['N']);c=(n/N.mean())**.25
    F=dict(duration=z(lambda x:x['time'][1])*c,space=z(lambda x:x['time'][2])*c**3,distance=z(lambda x:x['mean'])*c,hub=z(lambda x:x['hub']),linked=z(lambda x:x['top']/x['N0']));h=len(r)//2;p=np.mean([x['cret'] for x in r],0);w=lambda a,b:float(-2*np.log(p[b]/p[a])/np.log(b/a))
    o=dict(cells=float(N.mean()),began_at=began,stretched_for=r[-1]['stretched'],halves=[float(F['duration'][:h].mean()),float(F['duration'][h:].mean())],independent_readings=float(len(r)/tau(F['duration'])),walk=[w(10,30),w(30,100),w(100,300)],sites=float(z(lambda x:x['N0']/x['N']).mean()))
    for k,x in F.items():o[k]=[float(x.mean()),float(x.std()*(tau(x)/len(x))**.5)]
    return o
def merge(p,q,k):return (p[k][0]+q[k][0])/2,max((p[k][1]**2+q[k][1]**2)**.5/2,abs(p[k][0]-q[k][0])/2)# two starts: the mean, with the larger of the two kinds of error
def power(n,v,e):
    x,y,s=np.log(n),np.log(v),np.array(e)/np.array(v);w=1/s**2;X=(w*x).sum()/w.sum();return float((w*(x-X)*y).sum()/(w*(x-X)**2).sum()),float((w*(x-X)**2).sum()**-.5)
def instants(names):# space at one time: mean distance and walk inside it, against its size
    P=np.array([m for n in names for x in map(json.loads,open(f'{OUT}/{n}.jsonl')) if not x['warm'] for m in x['instants']]);e=np.exp(np.arange(np.log(80),np.log(P[:,0].max()),.35));c=np.array([P[(P[:,0]>=a)&(P[:,0]<b)].mean(0) for a,b in zip(e,e[1:]) if ((P[:,0]>=a)&(P[:,0]<b)).sum()>=20])
    if len(c)<2:return None
    return dict(sizes=c[:,0].tolist(),distance=c[:,1].tolist(),by_distance=float(1/np.polyfit(np.log(c[:,0]),np.log(c[:,1]),1)[0]),by_walk=[float(-2*np.log2(c[-1,3]/c[-1,2])),float(-2*np.log2(c[-1,4]/c[-1,3]))])
def score():
    import brute
    R={j[0]:read(j[0],j[1]['target']) for j in plan()};E=[]
    for D,n,a,c in((3,6,.5,.9),(4,7,.5,.7)):E+=[dict(x,D=D) for x in brute.compare(D,n,a,c,f'{OUT}/write{D}',1)[1]]
    S={};G={'1 the engine matches brute-force counts: 4 ratios, each within 4 standard errors or 1%':all(abs(x['measured']-x['exact'])<max(4*x['error'],.01*x['exact']) for x in E)}
    for a in PRICES:
        q={n:(R[f'{a}_{n}_short'],R[f'{a}_{n}_long']) for n in SIZES};S[a]={k:dict(values=[merge(*q[n],k)[0] for n in SIZES],errors=[merge(*q[n],k)[1] for n in SIZES]) for k in('duration','space','distance','hub','linked')}
        for k in('duration','space','distance'):S[a][k]['power']=power(SIZES,S[a][k]['values'],S[a][k]['errors'])
        S[a]['began_apart']=[float(np.log(q[n][1]['began_at']/q[n][0]['began_at'])) for n in SIZES];S[a]['ended_apart']=[float(np.log(q[n][1]['duration'][0]/q[n][0]['duration'][0])) for n in SIZES];S[a]['instant']=instants([f'{a}_{n}_{t}' for n in SIZES for t in('short','long')])
    settled={a:all(x>=.25 for x in S[a]['began_apart']) and all(abs(x)<=.1 for x in S[a]['ended_apart']) for a in PRICES}
    body={a:S[a]['space']['values'][-1]>=2*S[a]['space']['values'][0] and S[a]['duration']['values'][-1]>=1.15*S[a]['duration']['values'][0] and S[a]['hub']['values'][-1]<=2/3*S[a]['hub']['values'][0] for a in PRICES}
    for i,a in enumerate(PRICES):G[f'{2+i} a = {a} settles: at all four sizes the starts begin at least 25% apart and end within 10%']=settled[a]
    for i,a in enumerate(PRICES):G[f'{4+i} a = {a} is one extended body: from 2,000 to 16,000 cells space at least doubles, duration grows by at least 15%, and the busiest site loses at least a third of its share']=body[a]
    return dict(gates={k:bool(v) for k,v in G.items()},readings=S,exact=E,runs=R)
if __name__=='__main__':
    if not os.path.exists(f'{OUT}/write4'):
        for d in(3,4):subprocess.run(['g++','-O3','-march=native','-std=c++17',f'-DD={d}','-o',f'{OUT}/write{d}',f'{HERE}/write.cpp'],check=True)
    if MODE=='start':
        with Pool(4) as p:
            for n,c in p.map(lambda j:go(j,True),plan()):print(n,'failed' if c else open(f'{OUT}/{n}.jsonl').read().strip())
    if MODE=='run':
        J=[j for j in plan() if (j[1]['target']==16000)==(sys.argv[3]=='16000')];J.sort(key=lambda j:-j[1]['target']*(j[1]['warm']+j[1]['sweeps']))
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,J) if x[1]])
    if MODE=='score':
        R=score();t=lambda x:float(f'{x:.5g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
        json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{OUT if QUICK else HERE}/four.json','w'),indent=1);print(json.dumps(R['gates'],indent=1))
