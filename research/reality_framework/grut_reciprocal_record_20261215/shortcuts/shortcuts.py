"""Why does space at one instant grow shortcuts? Is it a typical random space, or does the rule hold its shape, or squeeze it?
python shortcuts.py scratch power        can the rule tell the answers apart? writes power.json here, before the freeze
python shortcuts.py scratch trial        ordinary and typical spaces only, none of ours. writes trial.json here, before the freeze
python shortcuts.py scratch run          the worlds, at the three settled prices
python shortcuts.py scratch typical      typical random spaces with the same numbers of cells and sites, and ordinary spaces
python shortcuts.py scratch score        writes shortcuts.json here"""
import sys,os,json,subprocess
import numpy as np
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];QUICK=os.environ.get('QUICK');os.makedirs(OUT,exist_ok=True)
SIZES=(500,1000) if QUICK else (2000,4000,8000,16000)
PRICES={-3:-.62} if QUICK else {-8:-.7,-6.5:-.68,-5.5:-.66}# only prices that have settled at every size. With each, a first guess at the price of cells
GOALS={-3:{500:5,1000:6},-8:{2000:5.5,4000:7,8000:5.5,16000:7},-6.5:{2000:6,4000:7,8000:7.5,16000:8.5},-5.5:{2000:6.5,4000:8,8000:8.5,16000:10}}# the short starts of the last two charters
THIN={500:2,1000:2,2000:2,4000:4,8000:8,16000:8}
SWEEPS={500:(400,1200),1000:(400,1200),2000:(20000,40000),4000:(30000,40000),8000:(40000,50000),16000:(60000,60000)};EVERY=40 if QUICK else 400# to settle, to score, and between readings
def known(a,n):# rounds these worlds were found to last in the last two charters
    if QUICK:return None
    p,k=('four_dimensions/four.json','-8') if a==-8 else ('price_range/prices.json',str(a));return json.load(open(f'{HERE}/../{p}'))['readings'][k]['duration']['values'][SIZES.index(n)]
def plan():
    J=[];s=1 if QUICK else 27124950
    for a,c in PRICES.items():
        for n in SIZES:
            for t in(1,2):s+=1;w0,w=SWEEPS[n];J.append((f'{a}_{n}_{t}',dict(target=n,ka=a,kc=c,clock=1,goal=GOALS[a][n],thin=THIN[n],longka=2,warm=w0,sweeps=w,every=EVERY,src=2,steps=80,seed=s,shape=1)))
    return J
def go(j):
    with open(f'{OUT}/{j[0]}.jsonl','w') as o,open(f'{OUT}/{j[0]}.err','w') as e:return j[0],subprocess.run([f'{OUT}/write4']+[f'{a}={b}' for a,b in j[1].items()],stdout=o,stderr=e).returncode
# ---- the one reading, for every kind of space: cells, sites, distance, cells at the busiest site, sites linked to the most linked, cells shut, stretch with the busiest closed, stretch with random ones closed
line=lambda c:f'{np.size(c)//4} '+' '.join(map(str,np.ravel(c)))+'\n'
def measure(lines):# stops if any space is not closed and whole
    one=lambda l:subprocess.run([f'{OUT}/measure'],input=''.join(l),capture_output=True,text=True,check=True).stdout.splitlines()
    with Pool(4) as p:q=np.array([list(map(float,x.split())) for part in p.map(one,[lines[i:i+10] for i in range(0,len(lines),10)]) for x in part])
    assert len(q)==len(lines);return q
def ours(name):
    r=[x for x in map(json.loads,open(f'{OUT}/{name}.jsonl')) if not x['warm']];return [line(x['shape']) for x in r],np.array([x['time'][1]*(int(name.split('_')[1])/x['N'])**.25 for x in r])
def tau(x):
    x=np.array(x)-np.mean(x);n=len(x);v=(x*x).mean();s=1.
    for k in range(1,n//2):
        s+=2*(x[:-k]*x[k:]).mean()/v
        if k>5*s:break
    return max(s,1.)
def mean(parts):# parts: two independent runs of one reading. The mean, with the larger of the two kinds of error
    m=[float(np.mean(p)) for p in parts];e=[float(np.std(p)*(tau(p)/len(p))**.5) for p in parts];return sum(m)/2,max((e[0]**2+e[1]**2)**.5/2,abs(m[0]-m[1])/2)
def at(parts,cells,sites,f):# the reading f (a logarithm) carried to exactly these counts, by a straight line in the logarithms of both
    q=np.concatenate(parts);X=lambda p:np.stack([np.log(p[:,0]/cells),np.log(p[:,1]/sites)],1);A=np.c_[np.ones(len(q)),X(q)];b=np.linalg.lstsq(A,f(q),rcond=None)[0];return mean([f(p)-X(p)@b[1:] for p in parts])
far=lambda q:np.log(q[:,2]);busy=lambda q:np.log(q[:,3]/q[:,0])
def ball(p,rng):
    from scipy.spatial import ConvexHull
    x=rng.normal(size=(p,4));return ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices
def typical(j):# started once from one of our own spaces, and once from an ordinary one
    name,start,cells,sites,seed=j;r=subprocess.run([f'{OUT}/typical',f'cells={cells}',f'sites={sites}',f'warm={600 if QUICK else 8000}',f'every={20 if QUICK else 60}',f'readings={20 if QUICK else 150}',f'seed={seed}'],input=start,capture_output=True,text=True)
    if r.returncode:return name,r.stderr
    open(f'{OUT}/typical_{name}.txt','w').write(r.stdout);return name,0
# ---- the frozen rule
SAME,HUB,ROUGH,TEETH,SHORT=.03,.15,.01,.08,.05# all in logarithms: distance taken as the same; busiest site's share taken as the same; largest error allowed; least gap between ordinary and typical; least shortfall that counts as shortcuts
def answer(x,e,h,he):# x: ours over typical, for distance. h: the same for the busiest site's share
    if e>ROUGH:return 'unclear'
    if abs(x)<=SAME:return 'typical' if abs(h)<=HUB else 'unclear'
    return 'held' if x-SAME>3*e else 'squeezed' if -x-SAME>3*e else 'unclear'
def verdict(ok,A):return 'not decided: a check failed' if not ok else A[0] if A[0]!='unclear' and len(set(A))==1 else 'mixed or unclear'
def chances():
    rng=np.random.default_rng(4);k=20000;out={}
    for x in(-.06,-.045,-.03,-.015,0,.015,.03,.045,.06,.09,.13):
        c={}
        for _ in range(k):v=verdict(True,[answer(x+rng.normal(0,.004),.004,0,0) for _ in range(3)]);c[v]=c.get(v,0)+1/k
        out[f'ours {100*x:+.1f}% against typical']={v:round(c.get(v,0),3) for v in('typical','held','squeezed','mixed or unclear')}
    from math import erf
    A=json.load(open(f'{HERE}/../price_range/after.json'))['slow swings: spread between fifths of a scored run, percent of duration'];L={2000:120000,4000:150000,8000:200000,16000:200000};miss=1.# the swings seen in the last charter; -8 is taken to swing as -6.5 does
    for a in PRICES:
        for n in SIZES:
            k=json.load(open(f'{HERE}/../'+('four_dimensions/four.json' if a==-8 else 'price_range/prices.json')))['readings'][str(a)]['duration'];i=SIZES.index(n);sd=((float(A[str(max(a,-6.5))][str(n)])/100)**2*(L[n]/5)/SWEEPS[n][1]/2+(k['errors'][i]/k['values'][i])**2)**.5;miss*=erf(.1/sd/2**.5)
    return dict(verdicts=out,chance_that_a_settled_world_misses_gate_2=round(1-miss,4))
def score():
    import count
    w=count.expected(.3,-1.5);h={}
    for r in Pool(4).map(lambda s:subprocess.run([f'{OUT}/typical','exact=40000000','mu=.3','nu=-1.5','most=7',f'seed={s}'],capture_output=True,text=True,check=True).stdout,(11,12,13,14)):
        for l in r.splitlines():a,b,c=map(int,l.split());h[a,b]=h.get((a,b),0)+c
    T=sum(h.values());E=[dict(sites=k[0],cells=k[1],expected=v,measured=h.get(k,0)/T) for k,v in w.items()]
    rng=np.random.default_rng(8);O=[measure([line(ball(p,rng)) for _ in range(10 if QUICK else 60)]) for p in(16,24,36,55,85,125,185,270)];c=np.polyfit([np.log(q[:,0]).mean() for q in O],[far(q).mean() for q in O],3);u=np.polyfit([np.log(q[:,0]).mean() for q in O],[busy(q).mean() for q in O],3)
    G={}
    for a in PRICES:
        for n in SIZES:
            z=[ours(f'{a}_{n}_{t}') for t in(1,2)];P=[measure(x[0]) for x in z];q=np.concatenate(P);n3,n0=(int(round(float(v))) for v in q[:,:2].mean(0));D=mean([x[1] for x in z]);t=[measure(open(f'{OUT}/typical_{a}_{n}_{s}.txt').readlines()) for s in('ours','ordinary')]
            L,H=at(P,n3,n0,far),at(P,n3,n0,busy);tl,th=mean([far(p) for p in t]),mean([busy(p) for p in t]);l=np.log(n3);o=float(np.polyval(c,l));K=known(a,n)
            G[a,n]=dict(cells=n3,sites=n0,duration=D,duration_known=K,distance=dict(ours=float(np.exp(L[0])),typical=float(np.exp(tl[0])),ordinary=float(np.exp(o))),busiest=dict(ours=float(np.exp(H[0])),typical=float(np.exp(th[0])),ordinary=float(np.exp(np.polyval(u,l)))),ours_over_typical=(L[0]-tl[0],(L[1]**2+tl[1]**2)**.5),ours_over_ordinary=(L[0]-o,L[1]),ordinary_over_typical=o-tl[0],busiest_over_typical=(H[0]-th[0],(H[1]**2+th[1]**2)**.5),two_starts_apart=float(far(t[0]).mean()-far(t[1]).mean()),
                linked=dict(ours=float((q[:,4]/q[:,1]).mean()),typical=float(np.mean([(p[:,4]/p[:,1]).mean() for p in t]))),closing=dict(ours=[float(q[:,6].mean()),float(q[:,7].mean())],typical=[float(np.mean([p[:,i].mean() for p in t])) for i in(6,7)]))
            G[a,n]['answer']=answer(*G[a,n]['ours_over_typical'],*G[a,n]['busiest_over_typical'])
    top=SIZES[-1];B=[G[a,top] for a in PRICES];g={'1 the generator of typical spaces matches the exact list of small ones: 7 counts, each within 2%':all(abs(x['measured']/x['expected']-1)<.02 for x in E),
        '2 every world lasts as long as was found before, within 10%':all(QUICK or abs(np.log(x['duration'][0]/x['duration_known']))<=.1 for x in G.values()),
        '3 the shortcuts are there again: at the largest size space is at least 5% shorter across than ordinary space, at every price':all(-x['ours_over_ordinary'][0]-SHORT>3*x['ours_over_ordinary'][1] for x in B),
        '4 the comparison can be trusted: typical spaces from two unlike starts agree within 2% everywhere, and at the largest size ordinary space is at least 8% longer across than typical':all(abs(x['two_starts_apart'])<=.02 for x in G.values()) and all(x['ordinary_over_typical']>=TEETH for x in B)}
    steps={}
    for a in PRICES:
        q=[G[a,n] for n in SIZES];l=np.diff(np.log2([x['cells'] for x in q]));steps[str(a)]={k:dict(added_per_doubling=(np.diff([x['distance'][k] for x in q])/l).tolist(),dimension=(l/np.diff(np.log2([x['distance'][k] for x in q]))).tolist()) for k in('ours','typical','ordinary')};steps[str(a)]['sites_as_a_power_of_cells']=float(np.polyfit(np.log([x['cells'] for x in q]),np.log([x['sites'] for x in q]),1)[0])
    return dict(gates={k:bool(v) for k,v in g.items()},verdict=verdict(all(g.values()),[x['answer'] for x in B]),answers={str(a):G[a,top]['answer'] for a in PRICES},readings={f'{a}, {n}':v for (a,n),v in G.items()},growth=steps,exact=E)
if __name__=='__main__':
    if MODE!='power':
        for o,s,f in(('write4','write.cpp',['-DD=4']),('typical','typical.cpp',[]),('measure','measure.cpp',[])):
            if not os.path.exists(f'{OUT}/{o}'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w',*f,'-o',f'{OUT}/{o}',f'{HERE}/{s}'],check=True)
    if MODE=='power':R=chances();json.dump(R,open(f'{HERE}/power.json','w'),indent=1);print(json.dumps(R,indent=1))
    if MODE=='trial':
        rng=np.random.default_rng(7);o={p:[line(ball(p,rng)) for _ in range(40)] for p in(27,50,95,170)};row=lambda q:dict(cells=round(float(q[:,0].mean())),sites=round(float(q[:,1].mean())),distance=round(float(q[:,2].mean()),3),busiest=round(float((q[:,3]/q[:,0]).mean()),3),longer_with_busiest_closed=round(float(q[:,6].mean()),3),longer_with_random_closed=round(float(q[:,7].mean()),3))
        M={p:measure(x) for p,x in o.items()};J=[(f'trial_{p}',o[p][0],round(float(M[p][:,0].mean())),p,p) for p in o]+[(f'trial_{m}_{p}',o[p][0],1000,m,m+p) for m in(100,150,200,250) for p in(95,170)]
        with Pool(4) as p:print('failed spaces:',[x for x in p.map(typical,J) if x[1]])
        z=lambda n:row(measure(open(f'{OUT}/typical_{n}.txt').readlines()));R=dict(ordinary_and_typical_with_the_same_counts=[dict(ordinary=row(M[p]),typical=z(f'trial_{p}')) for p in o],typical_with_1000_cells_from_two_starts=[[z(f'trial_{m}_{p}') for p in(95,170)] for m in(100,150,200,250)]);json.dump(R,open(f'{HERE}/trial.json','w'),indent=1)
        for x in R.values():
            for y in x:print(y)
    if MODE=='run':
        J=sorted(plan(),key=lambda j:-j[1]['target']*(j[1]['warm']+j[1]['sweeps']))
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,J) if x[1]])
    if MODE=='typical':
        J=[];rng=np.random.default_rng(6);s=1 if QUICK else 27125000
        for a in PRICES:
            for n in SIZES:
                x=sum((ours(f'{a}_{n}_{t}')[0] for t in(1,2)),[]);q=measure(x);n3,n0=(int(round(float(v))) for v in q[:,:2].mean(0));i=int(np.argmin(abs(np.log(q[:,0]/n3))+abs(np.log(q[:,1]/n0))));p=max(8,int(round(n3/6)))
                for t,b in(('ours',x[i]),('ordinary',line(ball(p,rng)))):s+=1;J.append((f'{a}_{n}_{t}',b,n3,n0,s))
        with Pool(4) as p:print('failed spaces:',[x for x in p.map(typical,J) if x[1]])
    if MODE=='score':
        R=score();t=lambda x:float(f'{x:.5g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
        json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{OUT if QUICK else HERE}/shortcuts.json','w'),indent=1);print('done' if QUICK else json.dumps(dict(gates=R['gates'],verdict=R['verdict'],answers=R['answers']),indent=1))
