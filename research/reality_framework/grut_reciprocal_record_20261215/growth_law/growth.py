"""Does the power by which duration grows fall toward one third as worlds get larger, or has it stopped?
python growth.py scratch power                       chances of each verdict, and the rule tried on the solved case. Run before the freeze, writes power.json here
python growth.py scratch run 32000 | run 16000 | run small       the scored runs, about 60, 30 and 25 minutes on four cores
python growth.py scratch score                       writes growth.json here"""
import sys,os,json,subprocess
import numpy as np
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];QUICK=os.environ.get('QUICK');os.makedirs(OUT,exist_ok=True)
SMALL,LARGE=(500,1000,2000),(8000,16000,32000);THIRD=1/3
PRICES={-4:-.2,-2:-.05}# price of sites, and a first guess at the price of cells
GOALS={-4:{500:(8,11),1000:(10.5,15),2000:(14,19.5),8000:(20.5,25.5),16000:(25.5,32),32000:(33.5,43)},-2:{500:(8,11),1000:(10.5,15),2000:(14.5,20.5),8000:(16,26),16000:(21,33),32000:(29,45)}}# rounds at the short and the long start. Large worlds lengthen by about a fifth while they are fed to full size
SWEEPS={500:(10000,400000),1000:(15000,350000),2000:(15000,250000),8000:(20000,160000),16000:(30000,120000),32000:(40000,100000)}# to settle, and to score
def plan():
    J=[];s=27124500
    for a,c in PRICES.items():
        for n in SMALL+LARGE:
            for t,g in zip(('short','long'),GOALS[a][n]):s+=1;w0,w=(max(40,x//400) for x in SWEEPS[n]) if QUICK else SWEEPS[n];J.append((f'{a}_{n}_{t}',dict(target=n,ka=a,kc=c,clock=1,goal=g,thin=1 if n<=2000 else 8,longka=3,warm=w0,sweeps=w,every=max(1,w//(40 if QUICK else 500)),src=1,steps=80,seed=s)))
    return J
def go(j):
    with open(f'{OUT}/{j[0]}.jsonl','w') as o,open(f'{OUT}/{j[0]}.err','w') as e:return j[0],subprocess.run([f'{OUT}/write3']+[f'{a}={b}' for a,b in j[1].items()],stdout=o,stderr=e).returncode
# ---- readings
def tau(x):# integrated correlation, in units of the spacing between readings
    x=np.array(x)-np.mean(x);n=len(x);v=(x*x).mean();s=1.
    for k in range(1,n//2):
        s+=2*(x[:-k]*x[k:]).mean()/v
        if k>5*s:break
    return max(s,1.)
def read(name):
    r=list(map(json.loads,open(f'{OUT}/{name}.jsonl')));first=float(np.mean([x['time'][1] for x in r[1:4]]));r=[x for x in r if not x['warm']];z=lambda f:np.array([f(x) for x in r],float);F=dict(duration=z(lambda x:x['time'][1]),space=z(lambda x:x['time'][2]),distance=z(lambda x:x['mean']),steps=z(lambda x:x['inner'][0]));h=len(r)//2
    o=dict(began_at=first,stretched_for=r[-1]['stretched'],cells=float(z(lambda x:x['N']).mean()),halves=[float(F['duration'][:h].mean()),float(F['duration'][h:].mean())],independent_readings=float(len(r)/tau(F['duration'])),hub=float(z(lambda x:x['hub']).mean()))
    for k,x in F.items():o[k]=[float(x.mean()),float(x.std()*(tau(x)/len(x))**.5)]
    return o
def merge(p,q,k):# two starts: their mean, with the larger of the error from the readings and the error from their disagreement
    return (p[k][0]+q[k][0])/2,max((p[k][1]**2+q[k][1]**2)**.5/2,abs(p[k][0]-q[k][0])/2)
def power(n,v,e):# weighted straight line through logarithms: the power and its error
    x,y,s=np.log(n),np.log(v),np.array(e)/np.array(v);w=1/s**2;X=(w*x).sum()/w.sum();return float((w*(x-X)*y).sum()/(w*(x-X)**2).sum()),float((w*(x-X)**2).sum()**-.5)
def verdict(p1,s1,p2,s2,limit=THIRD):# the frozen rule
    if s2>.015:return 'too rough'
    e1,e2=p1-limit,p2-limit
    if p1-p2>2*(s1*s1+s2*s2)**.5 and e2<=e1/2 and e2>=-.05:return 'falls'
    if e2>2*s2:return 'stopped'
    return 'undecided'
def chances():
    rng=np.random.default_rng(1);out={};N=np.array(SMALL+LARGE,float);spread=.05;between=3500*(N/8000)**.7;err=spread*(between/(2*np.array([SWEEPS[int(n)][1] for n in N])))**.5
    worlds={'one third with a fixed offset, a = -4':1.53*N**THIRD-2.8,'one third with a fixed offset, a = -2':1.75*N**THIRD-4.9,'a steady power of 0.385':N**.385,'a steady power of 0.40':N**.40,'falls until 2,000 cells and then stops at 0.385':np.where(N<2000,(1.53*N**THIRD-2.8)/(1.53*2000**THIRD-2.8),(N/2000)**.385)}
    for k,T in worlds.items():
        c={}
        for _ in range(20000):v=T*np.exp(rng.normal(0,err));x=verdict(*power(N[:3],v[:3],err[:3]*v[:3]),*power(N[3:],v[3:],err[3:]*v[3:]));c[x]=c.get(x,0)+1/20000
        out[k]=dict(small=round(power(N[:3],T[:3],err[:3]*T[:3])[0],3),large=round(power(N[3:],T[3:],err[3:]*T[3:])[0],3),**{a:round(b,3) for a,b in sorted(c.items())})
    return dict(expected_error_percent=[round(100*float(x),2) for x in err],chances=out)
def solved():# two-dimensional cells: the length of space is a plain random walk, so duration can be sampled exactly. Its limit is 1/2
    r=np.random.default_rng(2);T=[];E=[];N=SMALL+LARGE
    for M in N:
        n=(M-2)//2;W=[]
        for _ in range(6000):
            s=np.array([1]*n+[-1]*(n+1),np.int8);r.shuffle(s);k=int(np.argmin(np.cumsum(s,dtype=int)))+1;s=np.concatenate([s[k:],s[:k]])[:-1];L=3+np.concatenate([[0],np.cumsum(s,dtype=int)]);t=r.exponential(1/L);a=(L*t).sum();W.append(a*a/(L*L*t).sum())
        T.append(np.mean(W));E.append(np.std(W)/len(W)**.5)
    p,q=power(N[:3],T[:3],E[:3]),power(N[3:],T[3:],E[3:]);return dict(rounds=[round(float(x),2) for x in T],small=p,large=q,verdict=verdict(*p,*q,limit=.5))
def score():
    import brute
    R={j[0]:read(j[0]) for j in plan()};E=[]
    for D,n,a,c in((2,6,.3,1.2),(3,6,.5,.9)):E+=[dict(x,D=D) for x in brute.compare(D,n,a,c,f'{OUT}/write{D}',1)[1]]
    S={};G={'1 the engine matches brute-force counts: 4 ratios, each within 4 standard errors or 1%':all(abs(x['measured']-x['exact'])<max(4*x['error'],.01*x['exact']) for x in E)}
    for a in PRICES:
        S[a]={}
        for k in('duration','space','distance','steps'):
            v=[merge(R[f'{a}_{n}_short'],R[f'{a}_{n}_long'],k) for n in SMALL+LARGE];c=[(R[f'{a}_{n}_short']['cells']+R[f'{a}_{n}_long']['cells'])/2 for n in SMALL+LARGE];y,e=[x[0] for x in v],[x[1] for x in v];S[a][k]=dict(values=y,errors=e,small=power(c[:3],y[:3],e[:3]),large=power(c[3:],y[3:],e[3:]))
        S[a]['cells']=c;d=S[a]['duration'];S[a]['verdict']=verdict(*d['small'],*d['large']);y,e=np.array(d['values']),np.array(d['errors']);N=np.array(c);fit={}
        A=np.stack([N**THIRD,np.ones(6)],1)/e[:,None];b,_,_,_=np.linalg.lstsq(A,y/e,rcond=None);fit['one third with an offset']=dict(slope=float(b[0]),offset=float(b[1]),misfit=float(((A@b-y/e)**2).sum()))
        q,_=power(N,y,e);s=e/y;w=1/s**2;l=(w*(np.log(y)-q*np.log(N))).sum()/w.sum();fit['one steady power']=dict(power=q,misfit=float((((np.log(y)-q*np.log(N)-l)/s)**2).sum()));S[a]['fits']=fit
    agree=lambda a:all(abs(np.log(R[f'{a}_{n}_short']['duration'][0]/R[f'{a}_{n}_long']['duration'][0]))<.08 for n in SMALL+LARGE)
    for i,a in enumerate(PRICES):G[f'{2+i} settled at a = {a}: short and long starts agree within 8% at all six sizes']=agree(a)
    for i,a in enumerate(PRICES):G[f'{4+i} at a = {a} the duration power falls toward one third']=S[a]['verdict']=='falls'
    return dict(gates={k:bool(v) for k,v in G.items()},verdicts={str(a):S[a]['verdict'] for a in PRICES},scaling=S,exact=E,runs=R)
def save(R,name):t=lambda x:float(f'{x:.5g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x;json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{OUT if QUICK else HERE}/{name}','w'),indent=1)
if __name__=='__main__':
    if MODE!='power' and not os.path.exists(f'{OUT}/write3'):
        for d in(2,3):subprocess.run(['g++','-O3','-march=native','-std=c++17',f'-DD={d}','-o',f'{OUT}/write{d}',f'{HERE}/write.cpp'],check=True)
    if MODE=='power':R=dict(chances(),solved=solved());save(R,'power.json');print(json.dumps(R,indent=1,default=float))
    if MODE=='run':
        J=[j for j in plan() if (sys.argv[3]=='small' and j[1]['target']<16000) or str(j[1]['target'])==sys.argv[3]];J.sort(key=lambda j:-j[1]['target']*(j[1]['warm']+j[1]['sweeps']))
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,J) if x[1]])
    if MODE=='score':R=score();save(R,'growth.json');print(json.dumps(R['gates'],indent=1),R['verdicts'])
