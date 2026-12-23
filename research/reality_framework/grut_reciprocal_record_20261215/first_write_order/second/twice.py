"""What holds a world together: writing every piece once, a clock, or both?
The second test, with a faster engine and larger worlds.
python twice.py scratch check | run | score      (score writes twice.json here; run needs about 25 minutes on four cores)"""
import sys,os,json,subprocess
import numpy as np
from concurrent.futures import ThreadPoolExecutor as Pool
import brute
HERE=os.path.dirname(os.path.abspath(__file__));OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];QUICK=os.environ.get('QUICK');os.makedirs(OUT,exist_ok=True)
def build():
    for d in(2,3,4):subprocess.run(['g++','-O3','-march=native','-std=c++17',f'-DD={d}','-o',f'{OUT}/write{d}',f'{HERE}/write.cpp'],check=True)
SMALL=((2,6,.3,2.2,0),(3,6,.5,2.6,0),(2,6,.3,1.2,1),(3,6,.5,.9,1),(4,7,.5,.9,1),(2,6,.3,2.,2),(3,6,.5,2.2,2))# cells, most sites, a, c, version: 0 first write, 1 both, 2 clock
NS=(2000,4000,8000,16000);A3=((-2,-.05),(-4,-.2))
def plan():
    J=[];s=27123900
    def add(name,D,n,a,c,w,w0,**k):
        nonlocal s;s+=1;w,w0=(max(80,w//200),max(80,w0//200)) if QUICK else (w,w0);thin=k.pop('thin',0)
        if thin:k.update(long=min(w0//5,4000) if not QUICK else w0//5,longka=3)
        J.append((name,D,dict(k,target=n,ka=a,kc=c,warm=w0,sweeps=w,every=max(1,w//(40 if QUICK else 160)),src=3,steps=300,seed=s)))
    for a,c in A3:
        for n,w,w0 in((16000,18000,16000),(8000,30000,20000),(4000,60000,20000),(2000,100000,15000)):
            for t in('fat','long'):add(f'both3_{a}_{n}_{t}',3,n,a,c,w,w0,clock=1,thin=t=='long')
        for n,w in((8000,4000),(2000,8000)):add(f'once3_{a}_{n}_fat',3,n,a,1.8,w,w);add(f'clock3_{a}_{n}_fat',3,n,a,1.2,w,w,clock=1,once=0)
    for n,w in((4000,200000),(2000,250000),(1000,300000),(500,400000)):add(f'both2_0_{n}_fat',2,n,0,.6,w,w//5,clock=1)
    add('both3_4_2000_fat',3,2000,4,1.2,10000,10000,clock=1)
    return J
def go(j):
    name,D,k=j
    with open(f'{OUT}/{name}.jsonl','w') as o,open(f'{OUT}/{name}.err','w') as e:return name,subprocess.run([f'{OUT}/write{D}']+[f'{a}={b}' for a,b in k.items()],stdout=o,stderr=e).returncode
# ---- readings
def load(n):return [x for x in map(json.loads,open(f'{OUT}/{n}.jsonl')) if not x['warm']]
def median(rows):# the middle distance between cells, between whole steps
    m=max(len(x['cball']) for x in rows);h=np.zeros(m)
    for x in rows:h[:len(x['cball'])]+=np.array(x['cball'])/sum(x['cball'])
    c=np.cumsum(h)/h.sum();i=int((c>=.5).argmax());b=c[i-1] if i else 0;return float(i-.5+(.5-b)/(c[i]-b))
def walk(rows,a,b):p=np.mean([x['cret'] for x in rows],0);return float(-2*np.log(p[b]/p[a])/np.log(b/a))
GRID=(np.arange(101)-50)/40+.0125
def round_world(p):# cos^p, the size of space over time in a round world of p + 1 dimensions, in units of its own width
    u=np.linspace(-np.pi/2,np.pi/2,20001);f=np.cos(u)**p;w=np.trapezoid(f,u)**2/np.trapezoid(f*f,u);return np.where(abs(GRID*w)<np.pi/2,np.cos(np.clip(GRID*w,-np.pi/2,np.pi/2))**p/(np.trapezoid(f,u)/w),0)
def read(name,D):
    r=load(name);m=lambda f:float(np.mean([f(x) for x in r]));o=dict(cells=m(lambda x:x['N']),chain=m(lambda x:x['span']),distance=median(r),walk=[walk(r,10,30),walk(r,30,100),walk(r,100,300)],hub=m(lambda x:x['hub']),busiest_site=m(lambda x:x['top']/x['N0']),kinds=np.mean([np.array(x['kinds'])/x['N'] for x in r],0).tolist())
    if 'time' in r[0]:
        T=[x['time'][1] for x in r];h=len(T)//2;P=np.array([x['profile'] for x in r]);q=(P/P.sum(1,keepdims=True)*40).mean(0);o.update(duration=float(np.mean(T)),halves=[float(np.mean(T[:h])),float(np.mean(T[h:]))],space=m(lambda x:x['time'][2]),profile=q.tolist(),misfit=float(abs(q-round_world(D-1)).sum()/40))
    return o
def ring(N,samples,seed,low=3):
    """The two-dimensional world with a clock, solved. Space is a ring of L links. A link splits in L ways, two merge in L ways, and L links wait a time 1/L on average.
    So each step has weight 1, and L makes a plain random walk from 3 back to 3 that never goes below 3. This leaves out the rule that two sites share at most one link."""
    r=np.random.default_rng(seed);n=(N-2)//2;W=[];S=[]
    for _ in range(samples):
        s=np.array([1]*n+[-1]*(n+1));r.shuffle(s);k=int(np.argmin(np.cumsum(s)))+1;s=np.concatenate([s[k:],s[:k]])[:-1]# cycle lemma: a uniform walk that stays at or above its start
        L=low+np.concatenate([[0],np.cumsum(s)]);t=r.exponential(1/L);a=(L*t).sum();b=(L*L*t).sum();W.append(a*a/b);S.append(b/a)
    return float(np.mean(W)),float(np.mean(S))
def power(x,y):return float(np.polyfit(np.log(x),np.log(y),1)[0])
def scaling(R,D,key,ns):# exponents against the number of cells, both starts together
    q=[[v for k,v in R.items() if k.startswith(f'{key}_{n}_')] for n in ns];g=lambda f:[float(np.mean([x[f] for x in z])) for z in q];c=g('cells');o=dict(cells=c,distance=power(c,g('distance')),chain=power(c,g('chain')),hub=g('hub'))
    if 'duration' in q[0][0]:o.update(duration=power(c,g('duration')),space=power(c,g('space')),durations=g('duration'),spaces=g('space'),distances=g('distance'))
    return o
def instants(names):# space at one instant, pooled: mean distance and walk inside it against its size
    P=np.array([m for n in names for x in load(n) for m in x['instants']]);e=np.exp(np.arange(np.log(100),np.log(P[:,0].max()),.35));c=np.array([P[(P[:,0]>=a)&(P[:,0]<b)].mean(0) for a,b in zip(e,e[1:]) if ((P[:,0]>=a)&(P[:,0]<b)).sum()>=20])
    return dict(sizes=c[:,0].tolist(),distance=c[:,1].tolist(),by_distance=1/power(c[:,0],c[:,1]),by_walk=float(-2*np.log2(c[-3:,4].mean()/c[-3:,3].mean())))
def exact():
    out=[]
    for D,n,a,c,clock in SMALL:out+=[dict(x,D=D,clock=clock) for x in brute.compare(D,n,a,c,f'{OUT}/write{D}',clock)[1]]
    return out
def score():
    R={n:read(n,D) for n,D,_ in plan()};E=exact();S={}
    for key,D,ns in[(f'both3_{a}',3,NS) for a,_ in A3]+[(f'{v}3_{a}',3,(2000,8000)) for a,_ in A3 for v in('once','clock')]+[('both2_0',2,(500,1000,2000,4000)),]:S[key]=scaling(R,D,key,ns)
    I={'3':instants([n for n in R if n.startswith('both3_-')])};X=[ring(int(c),4000,7+i) for i,c in enumerate(S['both2_0']['cells'])];Z=dict(cells=S['both2_0']['cells'],durations=[x[0] for x in X],spaces=[x[1] for x in X]);Z.update(duration=power(Z['cells'],Z['durations']),space=power(Z['cells'],Z['spaces']));together=lambda k,n:float(abs(np.mean([R[f'{k}_{n}_{t}']['profile'] for t in('fat','long')],0)-round_world(2)).sum()/40);near=lambda x,y,e=.05:abs(x-y)<=e;B=[f'both3_{a}' for a,_ in A3]
    agree=lambda key,ns:all(abs(np.log(R[f'{key}_{n}_fat']['duration']/R[f'{key}_{n}_long']['duration']))<.15 for n in ns);G={}
    G['1 the engine matches brute-force counts: all 14 ratios within 4 standard errors or 1%']=len(E)==14 and all(abs(x['measured']-x['exact'])<max(4*x['error'],.01*x['exact']) for x in E)
    G['2 solved case, two-dimensional cells with both: growth of duration and space within 0.1 of the exact solution at the same sizes']=near(S['both2_0']['duration'],Z['duration'],.1) and near(S['both2_0']['space'],Z['space'],.1)
    G['3 first write alone: the longest chain grows faster than N^0.6']=all(S[f'once3_{a}']['chain']>.6 for a,_ in A3)
    G['4 clock alone: duration grows more slowly than N^0.1']=all(S[f'clock3_{a}']['duration']<.1 for a,_ in A3)
    G['5 both: duration grows as N^(1/3), within 0.05']=all(near(S[k]['duration'],1/3) for k in B)
    G['6 both: space grows as N^(2/3), within 0.05']=all(near(S[k]['space'],2/3) for k in B)
    G['7 both: fat and long starts agree within 15% in duration at every size']=all(agree(k,NS) for k in B)
    G['8 both: the size of space over time follows a round world, cos^2, within 6% at 8,000 and 16,000 cells']=all(together(k,n)<.06 for k in B for n in(8000,16000))
    G['9 both: the busiest site loses its share of cells at every step up in size']=all(x>y for k in B for x,y in zip(S[k]['hub'],S[k]['hub'][1:]))
    P={'both: the middle distance grows as N^(1/3), within 0.05':all(near(S[k]['distance'],1/3) for k in B),'both, at a = 4: a body, with more than 50 open walls':R['both3_4_2000_fat']['space']>50,'a history has a direction: births and deaths differ in number':any(abs(np.array(x['kinds'])-np.array(x['kinds'])[::-1]).max()>1e-9 for n,x in R.items() if not n.startswith('clock'))}
    return dict(gates={k:bool(v) for k,v in G.items()},**{'predicted to fail':{k:bool(v) for k,v in P.items()}},scaling=S,solved=Z,profiles={f'{k}_{n}':together(k,n) for k in B for n in NS},instants=I,exact=E,runs=R)
if __name__=='__main__':
    build()
    if MODE=='check':[print(x) for x in exact()]
    if MODE=='run':
        J=plan();J.sort(key=lambda j:-j[2]['target']*(j[2]['warm']+j[2]['sweeps'])*(1+(j[1]==4)))
        print(sum(j[2]['target']*(j[2]['warm']+j[2]['sweeps'])*(1+(j[1]==4)) for j in J)/2.8e6/240,'minutes expected',flush=True)
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,J) if x[1]])
    if MODE=='score':
        R=score();t=lambda x:float(f'{x:.5g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
        json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{OUT if QUICK else HERE}/twice.json','w'),indent=1)
        for k in('gates','predicted to fail'):print(json.dumps(R[k],indent=1))
