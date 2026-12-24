"""Does the pull of counting ways keep up as space grows? Asked again, with starts from both sides and a past that is rewritten all the way down.
python both_sides.py scratch power        what the rule would say, and how often. writes power.json here, before the freeze
python both_sides.py scratch run          our spaces from near and far starts, the checks of the sampler, typical spaces from both sides
python both_sides.py scratch score        writes both_sides.json here"""
import sys,os,json,subprocess
import numpy as np
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));sys.path[:0]=[f'{HERE}/../ways'];OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];QUICK=os.environ.get('QUICK');os.makedirs(OUT,exist_ok=True)
# name: cells, sites, cells of past for each cell of space, sweeps to settle, sweeps to read, readings, runs. The counts are those of ordinary spaces of 80, 160, 320 and 640 sites
SETS={'448':(448,80,5,15000,45000,300,8),'963':(963,160,5,15000,35000,200,8),'2010':(2010,320,5,15000,35000,140,8),'4144':(4144,640,5,20000,30000,100,8),
    '448, half':(448,80,2.5,10000,40000,250,8),'963, half':(963,160,2.5,10000,30000,150,8),'2010, half':(2010,320,2.5,10000,30000,120,8),'4144, half':(4144,640,2.5,20000,30000,100,6),
    '448, twice':(448,80,10,8000,32000,200,8),'963, twice':(963,160,10,10000,30000,150,8)}
if QUICK:SETS={k:(n//8,m//8+6,p,300,600,20,r) for k,(n,m,p,_,_,_,r) in SETS.items()}
SIZES=('448','963','2010','4144');CROWD=.006
# checks of the sampler: cells, sites, past, sweeps, first sweep read, readings, first sweep with the old moves only, runs
CHECKS={'120, all moves':(120,28,480,60000,2000,1500,None,4),'120, old moves':(120,28,480,150000,2000,1500,-1200,4),'474, all moves':(474,82,1625,40000,5000,400,None,4),'474, old moves from there':(474,82,1625,250000,5000,800,5000,4)}
if QUICK:CHECKS={k:(60,16,150,3000,300,100,None if o is None else min(o,300),r) for k,(*_,o,r) in CHECKS.items()}
def plan():
    J=[];s=1 if QUICK else 27129000
    for z,(n,m,p,warm,go_,k,runs) in SETS.items():
        for r in range(runs):s+=1;J.append((f'{z}_{r}',dict(cells=n,sites=m,past=round(p*n),crowd=(0,CROWD)[r%2],sweeps=warm+go_,every=go_//k,seed=s)))
    for z,(n,m,p,sweeps,_,k,old,runs) in CHECKS.items():
        for r in range(runs):s+=1;J.append((f'{z}_{r}',dict(cells=n,sites=m,past=p,sweeps=sweeps,every=sweeps//k,seed=s,**({} if old is None else dict(old=old)))))
    return J
def cost(j):a=j[1];return (a['cells']+a['past'])*a['sweeps']*(.35 if 'old' in a else 1)
def go(j):
    with open(f'{OUT}/{j[0]}.txt','w') as o,open(f'{OUT}/{j[0]}.err','w') as e:return j[0],subprocess.run([f'{OUT}/past']+[f'{a}={b}' for a,b in j[1].items()],stdout=o,stderr=e).returncode
def sphere(m,rng):# random points on a round three-dimensional sphere, joined to their neighbours
    from scipy.spatial import ConvexHull
    x=rng.normal(size=(m,4));c=ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices;return f'{len(c)} '+' '.join(map(str,c.ravel()))+'\n'
FIRST='5 0 1 2 3 0 1 2 4 0 1 3 4 0 2 3 4 1 2 3 4\n'# the smallest space there is
def typical_jobs():return [((n,m),r,27129700+m+r) for n,m in sorted({v[:2] for v in SETS.values()}|{v[:2] for v in CHECKS.values() if v[0]>400 or QUICK}) for r in range(4)]
def typical(j):# from the smallest space, and from an ordinary one, which is much farther across
    (n,m),r,seed=j;q=subprocess.run([f'{OUT}/typical',f'cells={n}',f'sites={m}',f'warm={500 if QUICK else 8000}',f'every={20 if QUICK else 60}',f'readings={20 if QUICK else 300}',f'seed={seed}'],input=FIRST if r%2==0 else sphere(m,np.random.default_rng(seed)),capture_output=True,text=True);open(f'{OUT}/typical_{n}_{r}.txt','w').write(q.stdout);return f'typical_{n}_{r}',q.returncode
def far(lines):return np.array([list(map(float,x.split())) for x in subprocess.run([f'{OUT}/far'],input=''.join(lines),capture_output=True,text=True,check=True).stdout.splitlines()])
def read(name):# for each reading: sweep, cells of the past, 100 log of the distance. Every space must have exactly the counts asked for
    l=open(f'{OUT}/{name}.txt').readlines();q=far(l);j=dict(plan())[name];e=[x.split() for x in open(f'{OUT}/{name}.err')];e=np.array([list(map(int,x)) for x in e if len(x)==2 and x[0].isdigit()]);assert len(l)==len(q)==len(e) and (q[:,0]==j['cells']).all() and (q[:,1]==j['sites']).all();return np.c_[e[:,1],e[:,0],q[:,2]]
def ordinary(z):
    n,m=SETS[z][:2];rng=np.random.default_rng(27129900+m);q=far([sphere(m,rng) for _ in range(40 if QUICK else 200)]);d=q[:,2]-100/3*np.log(q[:,0]/n);return float(d.mean()),float(d.std()/len(d)**.5),float(q[:,0].mean())
def mean(x):x=np.array(x,float);return float(x.mean()),float(x.std(ddof=1)/len(x)**.5)# over independent runs
def compare(more,ka,N,seeds,steps,most):# against the exact count of ../ways/exact.py: how often does each kind of small past come up?
    import exact
    n,T=N;w=defaultdict(float)
    for (k,c,s),v in n.items():
        if c<=most:w[(*k,c)]+=v/120*np.exp(ka*s-1.2*c)
    z=sum(w.values())
    with Pool(4) as p:H=list(p.map(exact.visits,[[f'{OUT}/past',f'ka={ka}','kc=1.2',f'cap={most}',f'exact={steps}',f'seed={s}']+more for s in seeds]))
    assert set().union(*H)<=set(w),'the sampler found a past the count does not have'
    out=[]
    for k in w:
        a,e=mean([h.get(k,0)/sum(h.values()) for h in H]);q=w[k]/z
        if q>1e-4:out.append((abs(a-q)<=max(5*e,.02*q),abs(a/q-1),(a-q)/e if e else 0))
    return dict(kinds=len(w),compared=len(out),agree=int(sum(x[0] for x in out)),largest_difference_percent=round(100*max(x[1] for x in out),2),mean_square_in_errors=round(sum(x[2]**2 for x in out)/len(out),2))
# ---- the frozen rule, as in the last charter. Everything in points: 100 times the logarithm of one distance over another
HALVES=2.5# whole histories had 2.2 and 2.4 times the lead of one half
LEVEL=1.# points: a lead has levelled off if it falls by less than this as the past gets twice as long
MEET=1.5# points: how far apart the two sides may end
def keeps_up(L,e,G,flat):# leads and errors at the four sizes, the lead of ordinary space there, and whether every lead has levelled off
    d=G[-1]-G[0];k,ke=(L[-1]-L[0])/d,(e[0]**2+e[-1]**2)**.5/d;most,me=L[-1]/d,e[-1]/d;late,le=(L[-1]-L[-2])/(G[-1]-G[-2]),(e[-2]**2+e[-1]**2)**.5/(G[-1]-G[-2])
    if most+3*me<1 and late+3*le<1:return 'falls behind, and would even if both halves of a history pulled' if HALVES*(most+2*me)<1 else 'falls behind'
    if k>=.8 and k+2*ke>=1 and ke<=.15:return 'keeps up' if flat else 'not yet known: it seems to keep up, but a lead is still falling'
    return 'unclear'
def grows(L,e,flat):
    d,s=L[-1]-L[0],(e[0]**2+e[-1]**2)**.5
    if not flat:return 'not yet known: a lead is still falling as the past gets longer'
    return 'grows' if d-LEVEL>3*s else 'does not grow' if d+2*s<LEVEL else 'unclear'
def level(f,e):return f+2*e<LEVEL
def headline(ok,a):return a if ok else 'not decided: a check failed'
def score():
    import exact
    most=5 if QUICK else 6;N=exact.pasts((most,1));st=1000000 if QUICK else 8000000;S0=range(27129400,27129416)
    E={'mostly surface moves':compare([],0,N,S0,st,most),'mostly moves inside the past':compare(['inside=.8','flipping=.15'],0,N,[s+20 for s in S0],st,most),'the same with a price of sites of -1':compare(['inside=.8','flipping=.15'],-1,N,[s+40 for s in S0],st,most)}
    names=[j[0] for j in plan()];TJ=typical_jobs()
    with Pool(4) as p:Q=dict(zip(names,p.map(read,names)));O=dict(zip(SIZES,p.map(ordinary,SIZES)));tq=dict(zip([(n,r) for (n,_),r,_ in TJ],p.map(lambda j:far(open(f'{OUT}/typical_{j[0][0]}_{j[1]}.txt').readlines())[:,2].mean(),TJ)))
    T={}
    for n in {k[0] for k in tq}:t=[tq[n,r] for r in range(4)];T[n]=(*mean(t),float(np.mean(t[1::2])-np.mean(t[::2])))
    R={}
    for z,(n,m,p,warm,go_,k,runs) in SETS.items():
        q=[Q[f'{z}_{r}'] for r in range(runs)];x=[v[v[:,0]>=warm,2].mean()-T[n][0] for v in q];l,e=mean(x);h=warm+go_/2;drift=[v[v[:,0]>=h,2].mean()-v[(v[:,0]>=warm)&(v[:,0]<h),2].mean() for v in q];b=np.linspace(0,warm+go_,9)
        path=lambda s:[float(np.mean([v[(v[:,0]>=u)&(v[:,0]<=w),2].mean()-T[n][0] for v in q[s::2]])) for u,w in zip(b,b[1:])]
        R[z]=dict(cells=n,sites=m,cells_of_past=float(np.mean([v[v[:,0]>=warm,1].mean() for v in q])),typical=dict(points=T[n][0],error=T[n][1],far_less_near=T[n][2]),lead=(l,(e*e+T[n][1]**2)**.5),each_run_near_and_far_in_turn=x,near=mean(x[::2]),far=mean(x[1::2]),far_less_near=float(np.mean(x[1::2])-np.mean(x[::2])),while_held_far=float(np.mean([v[v[:,0]<0,2].mean()-T[n][0] for v in q[1::2]])),later_half_less_earlier=mean(drift),path_near=path(0),path_far=path(1))
        if z in O:R[z]['ordinary']=dict(points=O[z][0],error=O[z][1],mean_cells=O[z][2]);R[z]['lead_of_ordinary_space']=O[z][0]-T[n][0];R[z]['way_to_ordinary']=(l/R[z]['lead_of_ordinary_space'],R[z]['lead'][1]/R[z]['lead_of_ordinary_space'])
    C={z:mean([Q[f'{z}_{r}'][Q[f'{z}_{r}'][:,0]>=first,2].mean() for r in range(runs)]) for z,(_,_,_,_,first,_,_,runs) in CHECKS.items()}
    L,e,G=([R[z]['lead'][0] for z in SIZES],[R[z]['lead'][1] for z in SIZES],[R[z]['lead_of_ordinary_space'] for z in SIZES])
    def fall(a,b):x,y=mean(R[a]['each_run_near_and_far_in_turn']),mean(R[b]['each_run_near_and_far_in_turn']);return x[0]-y[0],(x[1]**2+y[1]**2)**.5# the same typical space is in both
    falls={**{f'{z}, 2.5 to 5':fall(f'{z}, half',z) for z in SIZES},**{f'{z}, 5 to 10':fall(z,f'{z}, twice') for z in SIZES if f'{z}, twice' in SETS}};flat={k:level(*v) for k,v in falls.items()}
    c1,c2=C['120, old moves'][0]-C['120, all moves'][0],C['474, old moves from there'][0]-C['474, all moves'][0]
    g={'1 the sampler matches the exact count of every past of up to six cells, with mostly surface moves, with mostly moves inside the past, and with a price of sites':all(v['agree']==v['compared'] for v in E.values()),
        '2 the old moves agree: within half a point at 120 cells from their own start, and within 1 point at 474 cells after going on alone from a settled past':abs(c1)<=.5 and abs(c2)<=1,
        '3 the two sides meet: every far start is held farther across than ordinary space, and at every size and length far and near runs end within 1.5 points':all(R[z]['while_held_far']>R[z.split(',')[0]]['lead_of_ordinary_space'] and abs(R[z]['far_less_near'])<=MEET for z in SETS),
        '4 nothing drifts: at every size and length the later half of the reading is within 1 point of the earlier half':all(abs(R[z]['later_half_less_earlier'][0])<=1 for z in SETS),
        '5 typical spaces from both sides agree within 1 point':all(abs(v[2])<=1 for v in T.values()),
        '6 there is something to keep up with: ordinary space gains at least 10 points on typical space':G[-1]-G[0]>=10}
    d=G[-1]-G[0];ok=all(g.values());a=all(flat.values());sh=lambda i,j:((L[j]-L[i])/(G[j]-G[i]),(e[i]**2+e[j]**2)**.5/(G[j]-G[i]))
    K=dict(share_of_the_pull_of_ordinary_space=sh(0,-1),at_most=(L[-1]/d,e[-1]/d),each_doubling=[sh(i,i+1) for i in range(len(SIZES)-1)],growth_of_the_lead=(L[-1]-L[0],(e[0]**2+e[-1]**2)**.5),growth_of_the_lead_of_ordinary_space=d)
    return dict(gates={k:bool(v) for k,v in g.items()},verdict=headline(ok,keeps_up(L,e,G,a)),does_the_lead_grow_at_all=headline(ok,grows(L,e,a)),fall_as_the_past_gets_twice_as_long=falls,levelled_off={k:bool(v) for k,v in flat.items()},keeping_up=K,readings=R,exact=E,old_moves=dict(points=C,difference_at_120=c1,difference_at_474=c2,typical_at_474=T.get(474)))
STRAY=(.2,.3,.35,.45);PULL=(6.4,14.,23.5,34.1)# points: how far one run strays from the next at the four sizes, from the pilots, and the lead of ordinary space, from trials on spaces that are not ours
def chances():
    rng=np.random.default_rng(6);k=20000;out={};e=[s/8**.5 for s in STRAY]
    for a,b,f in((3.5,3.5,0),(3.5,5,0),(3.5,8,0),(3.5,8,.4),(3.5,14,0),(3.5,20,0),(3.5,31.2,0),(3.5,31.2,.8)):
        c=Counter()
        for _ in range(k):
            L=[rng.normal(a+(b-a)*(g-PULL[0])/(PULL[-1]-PULL[0]),s) for g,s in zip(PULL,e)];flat=all(level(rng.normal(f,2**.5*s),2**.5*s) for s in e+e[:2]);c[keeps_up(L,e,PULL,flat)]+=1/k;c['growth: '+grows(L,e,flat)]+=1/k
        out[f'lead {a} at 448 cells and {b} at 4144, each falling by {f}']={v:round(x,3) for v,x in sorted(c.items()) if x>.0005}
    return out
if __name__=='__main__':
    for o,src in(('past',f'{HERE}/past.cpp'),('far',f'{HERE}/../size/far.cpp'),('typical',f'{HERE}/../shortcuts/typical.cpp')):
        if MODE!='power' and not os.path.exists(f'{OUT}/{o}'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',src],check=True)
    if MODE=='power':R=chances();json.dump(R,open(f'{HERE}/power.json','w'),indent=1);print(json.dumps(R,indent=1))
    if MODE=='run':
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,sorted(plan(),key=lambda j:-cost(j))) if x[1]]+[x for x in p.map(typical,typical_jobs()) if x[1]])
    if MODE=='score':
        R=score();t=lambda x:(float(f'{x:.5g}') if x==x else None) if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
        json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{HERE}/both_sides.json' if not QUICK else f'{OUT}/both_sides.json','w'),indent=1);print(json.dumps(dict(gates=R['gates'],verdict=R['verdict'],does_the_lead_grow_at_all=R['does_the_lead_grow_at_all']),indent=1))
