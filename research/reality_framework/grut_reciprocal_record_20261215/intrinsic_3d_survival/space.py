"""Which rules let a network keep its dimension when distance is only the number of links?
python space.py scratch check | run | score      (score writes space.json here; run needs about 12 minutes on four cores)"""
import sys,os,json,subprocess,itertools,collections
import numpy as np
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT=sys.argv[1];MODE=sys.argv[2];QUICK=os.environ.get('QUICK')
os.makedirs(OUT,exist_ok=True);SEED=27123100
def build():
    for d in(3,4):subprocess.run(['g++','-O3','-march=native','-std=c++17',f'-DD={d}','-o',f'{OUT}/cells{d}',f'{HERE}/cells.cpp'],check=True)
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-o',f'{OUT}/tangle',f'{HERE}/tangle.cpp'],check=True)

# ---- the runs
def plan():
    J=[];s=SEED
    def add(name,D,**k):
        nonlocal s;s+=1;w=k.pop('sweeps');w=max(40,w//50) if QUICK else w
        J.append((name,D,dict(k,seed=s,sweeps=w,every=max(1,w//(40 if QUICK else 100)))))
    one=dict(layered=1,T=40,src=3,steps=300)
    def body(name,D,n,ka,kb,sweeps,pack):add(name,D,**one,target=n,ka=ka,kb=kb,sweeps=sweeps,warm=(sweeps//50 if QUICK else sweeps)//3,pack=pack,packed=(sweeps//50 if QUICK else sweeps)//30)
    narrow={8000:4,16000:5,32000:7,64000:5};wide={8000:8,16000:10,32000:12,64000:9}
    for n,w in((32000,40000),(16000,50000),(8000,60000)):
        body(f'one3_1_{n}_narrow',3,n,1,0,w,narrow[n]);body(f'one3_1_{n}_wide',3,n,1,0,w,wide[n])
    for ka in(0,2):
        for n,w in((32000,30000),(8000,40000)):body(f'one3_{ka}_{n}_narrow',3,n,ka,0,w,narrow[n])
    body('one3_6_16000_narrow',3,16000,6,0,8000,5)
    for n,w in((64000,3000),(16000,6000)):
        body(f'one4_5.8_{n}_narrow',4,n,5.8,.6,w,narrow[n]);body(f'one4_5.8_{n}_wide',4,n,5.8,.6,w,wide[n])
    for D,ks in((3,(0,2,3,4,5)),(4,(0,2,3,5))):
        for l,name in((0,'none'),(2,'birth')):
            for ka in ks:
                for n,w in((16000,10000),(4000,16000)):add(f'{name}{D}_{ka}_{n}',D,layered=l,T=8,target=n,ka=ka,kb=0,sweeps=w,warm=max(40,w//50) if QUICK else w,src=3,steps=300)
    return J
def go(j):
    name,D,k=j
    with open(f'{OUT}/{name}.jsonl','w') as o,open(f'{OUT}/{name}.err','w') as e:return name,subprocess.run([f'{OUT}/cells{D}']+[f'{a}={b}' for a,b in k.items()],stdout=o,stderr=e).returncode
def tangle(L):
    o=subprocess.run([f'{OUT}/tangle',str(L),'0.2857142857','100','0','0',str(SEED+L)],capture_output=True,text=True,check=True).stdout.split('\n')
    r=[list(map(float,x.split())) for x in o if x];m=np.mean([x[3] for x in r if x[0]>=30]);return dict(sites=L**3,grid=r[0][3],mean=float(m),broken=r[-1][1])

# ---- the readings
def load(n):return [x for x in map(json.loads,open(f'{OUT}/{n}.jsonl')) if not x['warm']]
def median(rows):# the middle distance, between whole steps
    m=max(len(x['cball']) for x in rows);h=np.zeros(m)
    for x in rows:h[:len(x['cball'])]+=np.array(x['cball'])/sum(x['cball'])
    c=np.cumsum(h)/h.sum();i=int((c>=.5).argmax());b=c[i-1] if i else 0;return float(i-.5+(.5-b)/(c[i]-b))
def walk(rows,a,b):p=np.mean([x['cret'] for x in rows],0);return float(-2*np.log(p[b]/p[a])/np.log(b/a))
def body(w):# the unbroken run of moments around the fullest one that stay above 15% of its size (three-moment averages)
    w=np.array(w,float);T=len(w);s=(w+np.roll(w,1)+np.roll(w,-1))/3;b=int(s.argmax());k=[b]
    for d in(1,-1):
        i=(b+d)%T
        while s[i]>.15*s[b] and i not in k:k.append(i);i=(i+d)%T
    v=w[k];return v.sum(),v.sum()**2/(v*v).sum(),(v*v).sum()/v.sum(),v.sum()/w.sum()
def bodies(rows):
    B=np.array([body(x['walls']) for x in rows]);n=len(B)//10*10;b=B[:n].reshape(10,-1,4).mean(1);return dict(content=B[:,0].mean(),thickness=B[:,1].mean(),error=b[:,1].std(ddof=1)/10**.5,moment=B[:,2].mean(),share=B[:,3].mean())
def growth(n,v):return float(1/np.polyfit(np.log(n),np.log(v),1)[0])
def holds(D,g,w):return abs(g-D)<=.2*D and abs(w-D)<=.2*D
def halves(small,large,ns,D):# each half of the scored sweeps on its own. small and large are lists of runs
    out=[]
    for h in(0,1):
        cut=lambda r:r[h*(len(r)//2):(h+1)*(len(r)//2)];m=[float(np.mean([median(cut(r)) for r in q])) for q in(small,large)];g=growth(ns,m);w=float(np.mean([walk(cut(r),30,100) for r in large]));out.append(dict(median=m,growth=g,walk=w,holds=bool(holds(D,g,w))))
    return out
def moments(names):# pooled over runs: the size of a single moment against the distances and the walk inside it
    P=np.array([m for n in names for x in load(n) for m in x['moments']]);e=np.exp(np.arange(np.log(150),np.log(P[:,0].max()),.35));c=[]
    for a,b in zip(e,e[1:]):
        k=(P[:,0]>=a)&(P[:,0]<b)
        if k.sum()>=20:c.append(P[k].mean(0))
    c=np.array(c);z=P[P[:,0]>=150].mean(0);return dict(sizes=[round(float(x)) for x in c[:,0]],by_distance=growth(c[:,0],c[:,1]),by_walk=float(-2*np.log2(z[4]/z[3])))

# ---- checks on the engine and on the readings, against things known exactly
def exact(j):
    d,s=j;kc={3:1.6,4:1.45}[d];o=subprocess.run([f'{OUT}/cells{d}','layered=0','ka=.5',f'kc={kc}','eps=1e-12','target=1','exact=5000',f'seed={s}'],capture_output=True,text=True,check=True)
    h={(int(a),int(b)):int(c) for a,b,c in(l.split() for l in o.stdout.splitlines())};return [h[(d+3,n)]/h[(d+2,d+2)] for n in((8,9) if d==3 else(10,12))]
def grid(D,L):# a flat closed grid cut into cells
    f={};A=[]
    for x in itertools.product(range(L),repeat=D):
        for p in itertools.permutations(range(D)):
            y=list(x);v=[tuple(y)];c=len(A);A.append([])
            for a in p:y[a]+=1;v.append(tuple(y))
            for j in range(D+1):
                w=[v[i] for i in range(D+1) if i!=j];b=[min(q[a] for q in w)//L*L for a in range(D)];k=tuple(sorted(tuple(q[a]-b[a] for a in range(D)) for q in w))
                if k in f:o=f.pop(k);A[c].append(o);A[o].append(c)
                else:f[k]=c
    assert not f;A=np.array(A);n=len(A);d=np.full(n,-1);d[0]=0;q=collections.deque([0])
    while q:
        v=q.popleft()
        for w in A[v]:
            if d[w]<0:d[w]=d[v]+1;q.append(w)
    p=np.zeros(n);p[0]=1;r=[1.]
    for t in range(300):p=.5*p+.5*p[A].mean(1);r.append(p[0])
    row=[dict(cball=list(np.bincount(d)),cret=r)];return n,median(row),walk(row,30,100)
def check():
    R={}
    with Pool(4) as p:E=list(p.map(exact,[(d,s) for d in(3,4) for s in range(60,64)]))
    for d,r,t in((3,E[:4],(120/48*np.exp(.5-1.6*3),120/72*np.exp(.5-1.6*4))),(4,E[4:],(3*np.exp(.5-1.45*4),5*np.exp(.5-1.45*6)))):
        r=np.array(r);R[f'exact{d}']=dict(measured=r.mean(0).tolist(),error=(r.std(0,ddof=1)/2).tolist(),exact=list(map(float,t)))
    for D,Ls in((3,(7,11)),(4,(3,4,5))):
        G=[grid(D,L) for L in Ls];R[f'grid{D}']=dict(cells=[g[0] for g in G],growth=growth([g[0] for g in G],[g[1] for g in G]),walk=G[-1][2])
    return R
def score():
    R=dict(check=check(),tangle=[json.loads(l) for l in open(f'{OUT}/tangle.jsonl')]);G={}
    R['tangle_growth']=growth([x['sites'] for x in R['tangle']],[x['mean'] for x in R['tangle']]);A={}
    for D,ks in((3,(0,2,3,4,5)),(4,(0,2,3,5))):
        for name in('none','birth'):
            for ka in ks:
                q=load(f'{name}{D}_{ka}_16000');x=dict(halves=halves([load(f'{name}{D}_{ka}_4000')],[q],(4000,16000),D),hub=float(np.mean([y['top']/y['N0'] for y in q])))
                if name=='birth':x['fullest_two']=float(np.mean([max((a+b)/sum(y['walls']) for a,b in zip(y['walls'],y['walls'][1:]+y['walls'][:1])) for y in q]))
                A[f'{name}{D}_{ka}']=x
    R['arms']=A;O={}
    for j in plan():
        if j[0].startswith('one'):r=load(j[0]);O[j[0]]=dict(bodies(r),median=median(r),walk=[walk(r,10,30),walk(r,30,100),walk(r,100,300)],last=r[-1]['walls'])
    R['one']=O;F={}
    for ka,ns in((0,(8000,32000)),(1,(8000,16000,32000)),(2,(8000,32000))):
        z=[[O[f'one3_{ka}_{n}_{s}'] for s in('narrow','wide') if f'one3_{ka}_{n}_{s}' in O] for n in ns];a=lambda k:[float(np.mean([y[k] for y in x])) for x in z]
        F[ka]=dict(content=a('content'),thickness=a('thickness'),by_thickness=growth(a('content'),a('thickness')),by_moment=float(1/(1-1/growth(a('content'),a('moment')))),by_distance=growth(ns,a('median')),walk=float(np.mean([y['walk'][1] for y in z[-1]])),walk_long=float(np.mean([y['walk'][2] for y in z[-1]])))
        L=lambda n:[load(f'one3_{ka}_{n}_{s}') for s in('narrow','wide') if f'one3_{ka}_{n}_{s}' in O];F[ka]['halves']=halves(L(8000),L(32000),(8000,32000),3);F[ka]['holds']=all(x['holds'] for x in F[ka]['halves'])
    R['size']=F;R['moment3']=moments([n for n in O if n.startswith('one3_') and not n.startswith('one3_6')]);R['moment4']=moments([n for n in O if n.startswith('one4')])
    one=lambda x:x['thickness']>=4 and x['share']>=.75
    c=R['check'];G['1 engine matches exact counts within 2%, readings within 7% on flat grids']=all(abs(a/b-1)<.02 for d in(3,4) for a,b in zip(c[f'exact{d}']['measured'],c[f'exact{d}']['exact'])) and all(abs(c[f'grid{d}'][k]/d-1)<.07 for d in(3,4) for k in('growth','walk'))
    G['2 free swaps lose three dimensions']=R['tangle_growth']>5
    never=lambda name:not any(h['holds'] for k,x in A.items() if k.startswith(name) and k!=name+'4_0' for h in x['halves'])
    G['3 no order: no scored setting holds its dimension in either half']=never('none')
    G['4 birth order alone: no scored setting holds its dimension in either half']=never('birth')
    G['5 one-way order, three-dimensional cells: one body at every size, start and setting 0 to 2']=all(one(x) for k,x in O.items() if k.startswith('one3_') and not k.startswith('one3_6'))
    G['6 narrow and wide starts agree within 20% in thickness']=all(abs(np.log(O[f'one3_1_{n}_narrow']['thickness']/O[f'one3_1_{n}_wide']['thickness']))<.2 for n in(8000,16000,32000))
    G['7 one-way order holds three dimensions at setting 1: thickness, moment size, distance and walk']=F[1]['holds'] and all(abs(F[1][k]-3)<=.6 for k in('by_thickness','by_moment'))
    G['8 one-way order holds three dimensions at settings 0 and 2: distance and walk']=F[0]['holds'] and F[2]['holds']
    G['9 one-way order, four-dimensional cells: one body from both starts at both sizes']=all(one(x) for k,x in O.items() if k.startswith('one4'))
    G['10 four-dimensional cells: a moment is 3 +- 0.6 by distance']=abs(R['moment4']['by_distance']-3)<=.6
    G['11 four-dimensional cells: walk dimension of the whole climbs with walk length, above 2.4 at 64000 cells']=all(x['walk'][0]<x['walk'][1]<x['walk'][2] and x['walk'][2]>2.4 for k,x in O.items() if '64000' in k)
    R['predicted to fail']={'one-way order at setting 6 keeps one body':bool(one(O['one3_6_16000_narrow'])),'a moment is smooth space (walk dimension within 0.6 of 3)':bool(abs(R['moment4']['by_walk']-3)<=.6),'the whole with four-dimensional cells reads 4 +- 0.8 at 64000 cells':bool(all(abs(x['walk'][1]-4)<=.8 for k,x in O.items() if '64000' in k))}
    R['gates']={k:bool(v) for k,v in G.items()};return R
if __name__=='__main__':
    build()
    if MODE=='check':print(json.dumps(check(),indent=1))
    if MODE=='run':
        with open(f'{OUT}/tangle.jsonl','w') as o:
            for L in((8,12) if QUICK else(12,16,24,32)):o.write(json.dumps(tangle(L))+'\n')
        with Pool(4) as p:
            bad=[x for x in p.map(go,plan()) if x[1]]
        print('failed runs:',bad)
    if MODE=='score':
        R=score();t=lambda x:round(x,4) if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
        json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{OUT if QUICK else HERE}/space.json','w'),indent=1)
        for k in('gates','predicted to fail'):print(json.dumps(R[k],indent=1))
