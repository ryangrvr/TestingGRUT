"""Does the pull of counting ways keep up as space grows? Ordinary space pulls away from typical space. Do spaces weighed by the ways to build them pull away as fast?
python size.py scratch power        what the rule would say, and how often. writes power.json here, before the freeze
python size.py scratch run          the spaces, each as often as there are ways to build it, and typical spaces with the same counts
python size.py scratch score        writes size.json here"""
import sys,os,json,subprocess
import numpy as np
from collections import Counter
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));sys.path[:0]=[f'{HERE}/../ways'];OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];QUICK=os.environ.get('QUICK');os.makedirs(OUT,exist_ok=True)
# name: cells, sites, shortest and longest past in cells for each cell of space, sweeps to settle, sweeps between readings, readings, push at first and at last. The counts are those of ordinary spaces of 80, 160 and 320 sites
SETS={'448':(448,80,2,6,1000000,6000,400,2e-7,2e-8),'963':(963,160,2,6,1000000,6000,400,1.6e-7,1.6e-8),'2010':(2010,320,2,6,800000,6000,370,1e-7,1.25e-8),
    'longer pasts':(448,80,2,12,1500000,15000,500,2e-7,2e-8),'as in the last test':(474,82,500/474,2000/474,500000,4000,250,1e-6,1e-7)}
if QUICK:SETS={k:(n//4,m//4+3,a,b,80000,200,60,2e-6,2e-7) for k,(n,m,a,b,*_) in SETS.items()}
SIZES=('448','963','2010');RUNS=8;KC=1.646;LAST=2.9352# the lead with the price off in the last test, at 474 cells
def plan():
    J=[];s=1 if QUICK else 27127000
    for z,(n,m,a,b,warm,every,k,p,q) in SETS.items():
        for r in range(RUNS):s+=1;J.append((f'{z}_{r}',dict(cells=n,sites=m,past=round(b*n),least=round(a*n),wide=100 if n<500 else round(n/4.5),kc=KC,push=p,floor=q,over=(1,2)[r%2],warm=warm,every=every,readings=k,seed=s)))
        for r in range(4):s+=1;J.append((f'{z}_typical_{r}',dict(cells=n,sites=m,past=0,over=(1,2)[r%2],warm=2000 if QUICK else 20000,every=100,readings=200,seed=s)))
    return J
cost=lambda j:j[1]['cells']*(j[1]['warm']+j[1]['every']*j[1]['readings'])
def go(j):
    with open(f'{OUT}/{j[0]}.txt','w') as o,open(f'{OUT}/{j[0]}.err','w') as e:return j[0],subprocess.run([f'{OUT}/ways']+[f'{a}={b}' for a,b in j[1].items()],stdout=o,stderr=e).returncode
def far(lines):return np.array([list(map(float,x.split())) for x in subprocess.run([f'{OUT}/far'],input=''.join(lines),capture_output=True,text=True,check=True).stdout.splitlines()])
def read(name):# for each reading: cells in the past for each cell of space, and 100 log of the distance
    l=open(f'{OUT}/{name}.txt').readlines();q=far(l);e=[x.split() for x in open(f'{OUT}/{name}.err')];p=np.array([int(x[0]) for x in e if len(x)==2 and x[0].isdigit()],float);assert len(q)==len(l)==len(p);return np.c_[p/q[:,0],q[:,2],q[:,:2]]
def ordinary(z):# random points on a round three-dimensional sphere, joined to their neighbours
    from scipy.spatial import ConvexHull
    n,m=SETS[z][:2];rng=np.random.default_rng(27127900+m);L=[]
    for _ in range(40 if QUICK else 200):x=rng.normal(size=(m,4));c=ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices;L.append(f'{len(c)} '+' '.join(map(str,c.ravel()))+'\n')
    q=far(L);d=q[:,2]-100/3*np.log(q[:,0]/n);return float(d.mean()),float(d.std()/len(d)**.5),float(q[:,0].mean())
def mean(x):x=np.array(x,float);return float(x.mean()),float(x.std(ddof=1)/len(x)**.5)# over independent runs
# ---- the frozen rule. Everything in points: 100 times the logarithm of one distance over another
HALVES=2.5# whole histories had 2.2 and 2.4 times the lead of one half in the last test
LEVEL=1.# points: a lead has levelled off if it falls by less than this
def keeps_up(L,e,G,flat):# leads and errors at the three sizes, the lead of ordinary space there, and whether every lead has levelled off
    d=G[2]-G[0];k,ke=(L[2]-L[0])/d,(e[0]**2+e[2]**2)**.5/d;most,me=L[2]/d,e[2]/d;late,le=(L[2]-L[1])/(G[2]-G[1]),(e[1]**2+e[2]**2)**.5/(G[2]-G[1])
    if most+3*me<1 and late+3*le<1:return 'falls behind, and would even if both halves of a history pulled' if HALVES*(most+2*me)<1 else 'falls behind'
    if k>=.8 and k+2*ke>=1 and ke<=.15:return 'keeps up' if flat else 'not yet known: it seems to keep up, but a lead is still falling'
    return 'unclear'
def grows(L,e,flat):
    d,s=L[2]-L[0],(e[0]**2+e[2]**2)**.5
    if not flat:return 'not yet known: a lead is still falling as the past gets longer'
    return 'grows' if d-LEVEL>3*s else 'does not grow' if d+2*s<LEVEL else 'unclear'
def level(f,e):return f+2*e<LEVEL
def headline(ok,a):return a if ok else 'not decided: a check failed'
def score():
    import exact
    N={1:exact.pasts((5 if QUICK else 6,1))};E={f'price {a}':exact.compare(f'{OUT}/ways',1,a,1.2,5 if QUICK else 6,N,[27127800+20*i+j for j in range(16)],2000000 if QUICK else 40000000) for i,a in enumerate((0,-1))}
    names=[j[0] for j in plan()]
    with Pool(4) as p:Q=dict(zip(names,p.map(read,names)));O=dict(zip(SIZES,p.map(ordinary,SIZES)))
    R={}
    for z,(n,m,a,b,*_) in SETS.items():
        t=[Q[f'{z}_typical_{r}'][:,1].mean() for r in range(4)];T,te=mean(t);q=[Q[f'{z}_{r}'] for r in range(RUNS)]
        def part(lo,hi):return [v[(v[:,0]>=lo)&(v[:,0]<=hi),1].mean()-T if ((v[:,0]>=lo)&(v[:,0]<=hi)).sum()>=10 else None for v in q]
        long={'longer pasts':(9,12.01),'as in the last test':((a+b)/2,b+.01)}.get(z,(4,6.01));early=(4,6) if z=='longer pasts' else (2,4);x=part(*long);y=part(*early);got=[v for v in x if v is not None];l,e=mean(got) if len(got)>1 else (float('nan'),)*2
        pair=[v-u for u,v in zip(x,y) if u is not None and v is not None];s=[[v for v in x[i::2] if v is not None] for i in(0,1)];cut=np.linspace(a,b,int(round((b-a)))+1) if z!='as in the last test' else np.linspace(a,b,5)
        R[z]=dict(cells=n,sites=m,typical=dict(points=T,error=te,starts_apart=float(np.mean(t[::2])-np.mean(t[1::2]))),lead=(l,(e*e+te*te)**.5),read_at_pasts_of=[float(v) for v in long],each_run=x,runs_read=len(got),starts_apart=float(np.mean(s[0])-np.mean(s[1])) if s[0] and s[1] else float('nan'),fall_with_length=mean(pair) if len(pair)>1 else (float('nan'),)*2,runs_in_fall=len(pair),
            by_length=[dict(cells_of_past_for_each_cell=[float(u),float(v)],lead=(mean(w) if len(w)>1 else None),runs=len(w)) for u,v in zip(cut,cut[1:]) for w in [[k for k in part(u,v) if k is not None]]])
        if z in O:R[z]['ordinary']=dict(points=O[z][0],error=O[z][1],mean_cells=O[z][2]);R[z]['lead_of_ordinary_space']=O[z][0]-T;R[z]['way_to_ordinary']=l/(O[z][0]-T)
    L,e,G=([R[z]['lead'][0] for z in SIZES],[R[z]['lead'][1] for z in SIZES],[R[z]['lead_of_ordinary_space'] for z in SIZES]);flat={z:R[z]['runs_in_fall']>=6 and level(*R[z]['fall_with_length']) for z in SIZES+('longer pasts',)}
    g={'1 the sampler matches the exact count of every past of up to six cells, with the price of sites off and on':all(v['agree']==v['compared'] for v in E.values()),
        '2 it finds the lead of the last test again, within 1 point':abs(R['as in the last test']['lead'][0]-LAST)<=1,
        '3 the runs have settled: two unlike starts agree within 2 points at every size, and at least six of the eight runs reach pasts of the lengths that are read':all(abs(R[z]['starts_apart'])<=2 and R[z]['runs_read']>=6 for z in SETS if z!='longer pasts'),
        '4 typical spaces from two unlike starts agree within 1 point':all(abs(R[z]['typical']['starts_apart'])<=1 for z in SETS),
        '5 there is something to keep up with: ordinary space leads typical by at least 10 points more at 2010 cells than at 448':G[2]-G[0]>=10}
    d=G[2]-G[0];ok=all(g.values());K=dict(share_of_the_pull_of_ordinary_space=((L[2]-L[0])/d,(e[0]**2+e[2]**2)**.5/d),at_most=(L[2]/d,e[2]/d),from_448_to_963=(L[1]-L[0])/(G[1]-G[0]),from_963_to_2010=((L[2]-L[1])/(G[2]-G[1]),(e[1]**2+e[2]**2)**.5/(G[2]-G[1])),growth_of_the_lead=(L[2]-L[0],(e[0]**2+e[2]**2)**.5),growth_of_the_lead_of_ordinary_space=d)
    return dict(gates={k:bool(v) for k,v in g.items()},verdict=headline(ok,keeps_up(L,e,G,all(flat.values()))),does_the_lead_grow_at_all=headline(ok,grows(L,e,all(flat.values()))),levelled_off={k:bool(v) for k,v in flat.items()},keeping_up=K,readings=R,exact=E)
STRAY=(.6,.7,.9);SLIP=.7# points: how far one run strays from the next at the three sizes, and how far the fall with length strays, from the pilots
PULL=(6.5,14.3,23.9)# the lead of ordinary space over typical, from the pilots
def chances():
    rng=np.random.default_rng(5);k=20000;out={};e=[s/RUNS**.5 for s in STRAY];se=SLIP/RUNS**.5
    for a,b,f in((3,3,0),(3,5,0),(3,5,.3),(3,5,.6),(3,7,0),(3,9,0),(3,15,0),(3,20.4,0),(3,20.4,.6)):
        c=Counter()
        for _ in range(k):
            L=[rng.normal(x,y) for x,y in zip((a,a+(b-a)*(PULL[1]-PULL[0])/(PULL[2]-PULL[0]),b),e)];flat=all(level(rng.normal(f,se),se) for _ in range(4));c[keeps_up(L,e,PULL,flat)]+=1/k;c['growth: '+grows(L,e,flat)]+=1/k
        out[f'lead {a} at 448 cells and {b} at 2010, each falling by {f}']={v:round(x,3) for v,x in sorted(c.items()) if x>.0005}
    return out
if __name__=='__main__':
    for o in('ways','far'):
        if MODE!='power' and not os.path.exists(f'{OUT}/{o}'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{o}.cpp'],check=True)
    if MODE=='power':R=chances();json.dump(R,open(f'{HERE}/power.json','w'),indent=1);print(json.dumps(R,indent=1))
    if MODE=='run':
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,sorted(plan(),key=lambda j:-cost(j))) if x[1]])
    if MODE=='score':
        R=score();t=lambda x:(float(f'{x:.5g}') if x==x else None) if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
        json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{HERE}/size.json' if not QUICK else f'{OUT}/size.json','w'),indent=1);print(json.dumps(dict(gates=R['gates'],verdict=R['verdict'],does_the_lead_grow_at_all=R['does_the_lead_grow_at_all']),indent=1))
