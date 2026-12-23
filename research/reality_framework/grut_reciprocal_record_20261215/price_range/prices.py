"""Is there a range of prices at which worlds of four-dimensional cells grow as ordinary spacetime does, in volume and in distance?
python prices.py scratch power                        can the rule tell a range from a tuned point? writes power.json here, before the freeze
python prices.py scratch start                        is every start reached? prints no durations
python prices.py scratch run a | run b | run c        the scored runs, in three parts
python prices.py scratch score                        writes prices.json here"""
import sys,os,json,subprocess
import numpy as np
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];QUICK=os.environ.get('QUICK');os.makedirs(OUT,exist_ok=True)
SIZES=(2000,4000,8000,16000)
PRICES={-6.5:-.68,-5.5:-.66,-4.5:-.64}# the midpoint of the last two prices, and one step to each side. With each, a first guess at the price of cells
GOALS={-6.5:{2000:(6,14.5),4000:(7,15.5),8000:(7.5,17),16000:(8.5,20)},-5.5:{2000:(6.5,15.5),4000:(8,17),8000:(8.5,20),16000:(10,21)},-4.5:{2000:(7,16.5),4000:(8.5,19.5),8000:(9.5,22),16000:(12,24)}}# rounds at which stretching stops, for the short and the long start. Worlds lengthen while they are fed to full size
THIN={2000:2,4000:4,8000:8,16000:8}# a start is stretched in a world this many times smaller, and then fed to full size
SWEEPS={2000:(30000,120000),4000:(50000,150000),8000:(110000,200000),16000:(200000,200000)}# to settle, counted from the end of stretching, and to score
def plan():
    J=[];s=27124900
    for a,c in PRICES.items():
        for n in SIZES:
            for t,g in zip(('short','long'),GOALS[a][n]):s+=1;w0,w=(max(40,x//500) for x in SWEEPS[n]) if QUICK else SWEEPS[n];J.append((f'{a}_{n}_{t}',dict(target=n,ka=a,kc=c,clock=1,goal=g,thin=THIN[n],longka=2,warm=w0,sweeps=w,every=max(1,w//(40 if QUICK else 500)),src=6,steps=300,seed=s)))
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
TOL,ROUGH=.025,.015# a tenth of one quarter; largest error allowed for the last doubling of the middle distance
def shape(v,e):# the power of each doubling, the power over the last two, and whether it is still falling, by more than 2 and by more than 3 standard errors
    v,e=np.array(v),np.array(e);d=np.diff(np.log2(v));s=((e[1:]/v[1:])**2+(e[:-1]/v[:-1])**2)**.5/np.log(2);trend=(d[-1]-d[0])/(len(d)-1);se=(s[-1]**2+s[0]**2)**.5/(len(d)-1)
    last=float(np.log2(v[-1]/v[-3])/2),float(((e[-1]/v[-1])**2+(e[-3]/v[-3])**2)**.5/np.log(2)/2)
    return dict(each=d.tolist(),each_error=s.tolist(),last_two=last,trend=(float(trend),float(se)),falling={k:bool(trend<-k*se or d[-1]-d[-2]<-k*(s[-1]**2+s[-2]**2)**.5) for k in(2,3)},rough=bool(s[-1]>ROUGH))
def judge(D,S,L):# frozen rule for one price. D, S, L: shape of duration, space and middle distance. Each answer is yes, no or unclear
    off=lambda x,o:(abs(x[0]-o)<=TOL,abs(x[0]-o)>max(TOL,3*x[1]))# within the tolerance; clearly outside it
    d,s=off(D['last_two'],.25),off(S['last_two'],.75);rough=max(D['last_two'][1],S['last_two'][1])>.02
    volume='no' if d[1] or s[1] else 'yes' if d[0] and s[0] and not rough else 'unclear'
    two,one=off(L['last_two'],.25),off((L['each'][-1],L['each_error'][-1]),.25)
    distance='no' if two[1] or one[1] or L['falling'][3] else 'yes' if two[0] and one[0] and not L['rough'] and not L['falling'][2] else 'unclear'
    return volume,distance
def verdict(V):# V: for each price, settled, body, volume, distance
    if not all(v['settled'] for v in V):return 'not decided: some price did not settle'
    good=[v['body'] and v['volume']=='yes' and v['distance']=='yes' for v in V]
    if all(good):return 'a range'
    if any(not v['body'] or v['volume']=='no' or v['distance']=='no' for v in V):return 'a point, not a range' if any(good) else 'no range'
    return 'undecided'
def chances():# how often each answer is given, for worlds of known kind at all three prices, with the noise seen in development between -5.5 and -4.5
    rng=np.random.default_rng(3);N=np.array(SIZES,float);tau_=np.array([4000,7500,15000,35000.]);T=np.array([SWEEPS[n][1] for n in SIZES]);eD=.055*np.sqrt(tau_/(2*T));eL=np.sqrt((.10/np.sqrt(6)/np.sqrt(1000))**2+(.3*eD)**2);out={}
    a8=np.array([8.208,9.503,10.927,12.441])
    for name,D,L in(('ordinary, exactly',N**.25,N**.25),('ordinary, with a fixed length of +1.5 added to every distance',N**.25,.95*N**.25+1.5),('volume ordinary, distances with a steady power of 0.21',N**.25,N**.21),('volume ordinary, distances slipping as at a = -8',N**.25,a8),('volume ordinary, distances passing 0.25 on the way down: 0.27, 0.25, 0.23',N**.25,np.cumprod([10,2**.27,2**.25,2**.23])),('everything as at a = -8: duration 0.278, distances slipping',N**.278,a8),('distances ordinary, duration 0.30',N**.30,N**.25)):
        c={};k=20000
        for _ in range(k):
            V=[]
            for _ in range(3):
                z=rng.normal(0,eD);d,l=D*np.exp(z),L*np.exp(.3*z+rng.normal(0,np.sqrt(np.maximum(eL**2-(.3*eD)**2,0))));a,b=judge(shape(d,d*eD),shape(N/D*np.exp(-z),N/D*eD),shape(l,l*eL));V.append(dict(settled=True,body=True,volume=a,distance=b))
            v=verdict(V);c[v]=c.get(v,0)+1/k
        out[name]={x:round(c.get(x,0),3) for x in('a range','a point, not a range','no range','undecided')}
    return dict(expected_error_percent=dict(duration=[round(100*float(x),2) for x in eD],distance=[round(100*float(x),2) for x in eL]),verdicts=out)
def score():
    import brute
    R={j[0]:read(j[0],j[1]['target']) for j in plan()};E=[]
    for D,n,a,c in((3,6,.5,.9),(4,7,.5,.7)):E+=[dict(x,D=D) for x in brute.compare(D,n,a,c,f'{OUT}/write{D}',1)[1]]
    S={};V={};G={'1 the engine matches brute-force counts: 4 ratios, each within 4 standard errors or 1%':all(abs(x['measured']-x['exact'])<max(4*x['error'],.01*x['exact']) for x in E)}
    for a in PRICES:
        q={n:(R[f'{a}_{n}_short'],R[f'{a}_{n}_long']) for n in SIZES};S[a]={k:dict(values=[merge(*q[n],k)[0] for n in SIZES],errors=[merge(*q[n],k)[1] for n in SIZES]) for k in('duration','space','distance','hub','linked')}
        for k in('duration','space','distance'):S[a][k].update(shape(S[a][k]['values'],S[a][k]['errors']))
        S[a]['began_apart']=[float(np.log(q[n][1]['began_at']/q[n][0]['began_at'])) for n in SIZES];S[a]['ended_apart']=[float(np.log(q[n][1]['duration'][0]/q[n][0]['duration'][0])) for n in SIZES]
        S[a]['instant_by_size']={n:instants([f'{a}_{n}_{t}' for t in('short','long')]) for n in SIZES};S[a]['instant']=instants([f'{a}_{n}_{t}' for n in SIZES for t in('short','long')])
        settled=all(x>=.25 for x in S[a]['began_apart']) and all(abs(x)<=.1 for x in S[a]['ended_apart']);body=S[a]['space']['values'][-1]>=2*S[a]['space']['values'][0] and S[a]['duration']['values'][-1]>=1.15*S[a]['duration']['values'][0] and S[a]['hub']['values'][-1]<=2/3*S[a]['hub']['values'][0]
        volume,distance=judge(S[a]['duration'],S[a]['space'],S[a]['distance']);V[a]=dict(settled=settled,body=body,volume=volume,distance=distance)
    A=list(PRICES)
    G['2 all three prices settle']=all(V[a]['settled'] for a in A);G['3 all three are one extended body']=all(V[a]['body'] for a in A);G['4 volume is ordinary at all three']=all(V[a]['volume']=='yes' for a in A);G['5 the middle distance is ordinary, and not still falling, at all three']=all(V[a]['distance']=='yes' for a in A)
    return dict(gates={k:bool(v) for k,v in G.items()},verdict=verdict([V[a] for a in A]),each_price={str(a):{k:(v if isinstance(v,str) else bool(v)) for k,v in V[a].items()} for a in A},readings=S,exact=E,runs=R)
if __name__=='__main__':
    if MODE!="power" and not os.path.exists(f'{OUT}/write4'):
        for d in(3,4):subprocess.run(['g++','-O3','-march=native','-std=c++17',f'-DD={d}','-o',f'{OUT}/write{d}',f'{HERE}/write.cpp'],check=True)
    if MODE=='start':
        with Pool(4) as p:
            for n,c in p.map(lambda j:go(j,True),plan()):print(n,'failed' if c else open(f'{OUT}/{n}.jsonl').read().strip())
    if MODE=='power':R=chances();json.dump(R,open(f'{HERE}/power.json','w'),indent=1);print(json.dumps(R,indent=1))
    if MODE=='run':
        part=lambda j:'c' if j[1]['target']<8000 else ('b' if j[1]['ka']!=-5.5 else 'c') if j[1]['target']==8000 else 'b' if j[1]['ka']==-5.5 else 'a'
        J=[j for j in plan() if part(j)==sys.argv[3]];J.sort(key=lambda j:-j[1]['target']*(j[1]['warm']+j[1]['sweeps']))
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,J) if x[1]])
    if MODE=='score':
        R=score();t=lambda x:float(f'{x:.5g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
        json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{OUT if QUICK else HERE}/prices.json','w'),indent=1);print(json.dumps(R['gates'],indent=1),R['verdict'],json.dumps(R['each_price'],indent=1))
