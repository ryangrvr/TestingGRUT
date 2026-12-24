"""Written after the scored run. It changes no gate and gives no verdict.
python after.py scored_scratch run     the space of the last test again, on new seeds and with runs as long as they were there. Half an hour on four cores
python after.py scored_scratch far     every size again from spaces that start much too far across. Three quarters of an hour on four cores
python after.py scored_scratch last    the space of the last test from there too. Twenty minutes
python after.py scored_scratch read    those runs, and further readings of the scored ones. Writes after.json"""
import sys,os,json,itertools,subprocess
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
WHAT=sys.argv[2];sys.argv=['x',sys.argv[1],'none']
import size as w
READ=w.read;CACHE={}
def read(n):
    if n not in CACHE:CACHE[n]=READ(n)
    return CACHE[n]
w.read=read# reading two thousand cells takes a while
RUNS=12;Z='as in the last test'
def jobs():return [(f'again_{r}',dict(cells=474,sites=82,past=2000,least=500,wide=100,kc=w.KC,push=1e-6,floor=1e-7,over=(1,2)[r%2],warm=2000000,every=10000,readings=300,seed=27128000+r)) for r in range(RUNS)]
HOLD=15# readings, 6000 sweeps apart, before the penalty that makes space too far across is switched off
def far_jobs():# as long as the scored runs
    out=[]
    for z in ('2010','963','448'):
        n,m,a,b,warm,every,k,p,q=w.SETS[z]
        for r in range(4):out.append((f'far_{z}_{r}',dict(cells=n,sites=m,past=round(b*n),least=round(a*n),wide=100 if n<500 else round(n/4.5),kc=w.KC,push=p,floor=q,over=1,warm=160000,every=every,readings=(warm+every*k-160000)//every,crowd=.006,hold=HOLD,seed=27128100+int(z)+r)))
    return out
def last_jobs():# the smaller space of the last test, from the far side, as long as its runs were, with the price of sites off and on
    return [(f'far_last_{k}_{r}',dict(cells=474,sites=82,past=2000,least=500,wide=100,ka=ka,kc=kc,push=1e-6,floor=1e-7,over=1,warm=160000,every=10000,readings=484,crowd=.006,hold=9,seed=27128200+10*i+r)) for i,(k,ka,kc) in enumerate((('off',0,w.KC),('on',-8,1.41))) for r in range(4)]
def go(j):
    with open(f'{w.OUT}/{j[0]}.txt','w') as o,open(f'{w.OUT}/{j[0]}.err','w') as e:return j[0],subprocess.run([f'{w.OUT}/far_start']+[f'{a}={b}' for a,b in j[1].items()],stdout=o,stderr=e).returncode
def lines(n):return open(f'{w.OUT}/{n}.txt').readlines()
def check(l):# other code: is it a closed space, and how far across is it? walls matched in a dictionary, ways found by SciPy
    c=np.array(l.split()[1:],int).reshape(-1,4);u={};E=set();ring={}
    for i,x in enumerate(c):
        x=sorted(map(int,x));assert len(set(x))==4
        for t in itertools.combinations(x,3):u.setdefault(t,[]).append(i)
        E.update(itertools.combinations(x,2))
        for a in x:ring.setdefault(a,[]).append(tuple(b for b in x if b!=a))
    p=np.array(list(u.values()));assert p.shape==(2*len(c),2);round_=all(len({v for t in f for v in t})-len({e for t in f for e in itertools.combinations(t,2)})+len(f)==2 for f in ring.values())# what surrounds each site is a sphere
    d=shortest_path(csr_matrix((np.ones(len(p)),p.T),(len(c),)*2),directed=False,unweighted=True);assert np.isfinite(d).all()
    return len(c),len(ring),bool(round_ and len(ring)-len(E)+len(u)-len(c)==0),100*np.log(d.mean()),max(map(len,ring.values()))/len(c)
if WHAT=='run':
    with w.Pool(4) as p:print('failed runs:',[x for x in p.map(w.go,jobs()) if x[1]])
if WHAT=='far':
    subprocess.run([sys.executable,f'{w.HERE}/far_start.py',f'{w.OUT}/far_start.cpp'],check=True);subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{w.OUT}/far_start',f'{w.OUT}/far_start.cpp'],check=True)
    with w.Pool(4) as p:print('failed runs:',[x for x in p.map(go,far_jobs()) if x[1]])
if WHAT=='last':
    with w.Pool(4) as p:print('failed runs:',[x for x in p.map(go,last_jobs()) if x[1]])
if WHAT=='read':
    from multiprocessing import Pool as Procs
    P=Procs(4);J=json.load(open(f'{w.HERE}/size.json'));G=J['readings'];R={}
    # ---- 1. the lead of the last test, again
    T,te=G[Z]['typical']['points'],G[Z]['typical']['error'];q=[w.read(f'again_{r}') for r in range(RUNS)];lo=1250/474
    x=[v[v[:,0]>=lo,1].mean()-T for v in q];l,e=w.mean(x);old=json.load(open(f'{w.HERE}/../ways/ways.json'))['readings']['-8']['arms']['price of sites off']['lead']
    R['the lead of the last test again']=dict(last_test=old,scored_here=G[Z]['lead'],again=(l,(e*e+te*te)**.5),each_run=[float(v) for v in x],starts_apart=float(np.mean(x[::2])-np.mean(x[1::2])),all_three=(lambda y,s:(float((y/s**2).sum()/(1/s**2).sum()),float((1/s**2).sum()**-.5),float((((y-(y/s**2).sum()/(1/s**2).sum())/s)**2).sum())))(np.array([old[0],G[Z]['lead'][0],l]),np.array([old[1],G[Z]['lead'][1],(e*e+te*te)**.5])))
    # ---- 2. other code, and the busiest site
    o=R['read again by other code']={}
    for z in w.SIZES:
        n,m=w.SETS[z][:2];S=[(f'{z}_{r}',i) for r in range(w.RUNS) for i in range(5,len(lines(f'{z}_{r}')),60)][:48];typ=[(f'{z}_typical_{r}',i) for r in range(4) for i in range(5,200,20)];out={}
        for k,s in(('ours',S),('typical',typ)):
            L=[lines(a)[i] for a,i in s];c=P.map(check,L,2);f=w.far(L)[:,2];out[k]=dict(spaces=len(L),closed_and_with_the_right_counts=int(sum(v[0]==n and v[1]==m and v[2] for v in c)),largest_difference_in_points=float(np.abs(f-[v[3] for v in c]).max()),share_of_cells_at_the_busiest_site=float(np.mean([v[4] for v in c])))
        from scipy.spatial import ConvexHull
        rng=np.random.default_rng(m);b=[]
        for _ in range(40):y=rng.normal(size=(m,4));h=ConvexHull(y/np.linalg.norm(y,axis=1)[:,None]).simplices;b.append(np.bincount(h.ravel()).max()/len(h))
        out['ordinary']=dict(share_of_cells_at_the_busiest_site=float(np.mean(b)));o[z]=out
    # ---- 3. what each doubling adds
    D={z:dict(typical=G[z]['typical']['points'],ours=G[z]['typical']['points']+G[z]['lead'][0],ordinary=G[z]['ordinary']['points']) for z in w.SIZES};R['what each doubling adds, in points, and the dimension that goes with it']={f'{a} to {b}':{k:dict(points=D[b][k]-D[a][k],dimension=100*np.log(G[b]['cells']/G[a]['cells'])/(D[b][k]-D[a][k])) for k in D[a]} for a,b in(('448','963'),('963','2010'))}
    R['way to ordinary space']={z:(G[z]['lead'][0]/G[z]['lead_of_ordinary_space'],G[z]['lead'][1]/G[z]['lead_of_ordinary_space']) for z in w.SIZES}
    # ---- 4. both halves. The rule asked for the least favourable reading times 2.5 to be below 1. Beside it the best reading, and whole histories as they were grown in an earlier test
    k,ke=J['keeping_up']['share_of_the_pull_of_ordinary_space'];a,ae=J['keeping_up']['at_most'];s,se=J['keeping_up']['from_963_to_2010'];H=w.HALVES
    B=R['both halves']=dict(as_the_rule_asked=H*(a+2*ae),best_reading=(H*k,H*ke),last_doubling=(H*s,H*se),whole_histories_as_grown={})
    V=json.load(open(f'{w.HERE}/../shortcuts/shortcuts.json'))['readings']
    for p in sorted({x.split(',')[0] for x in V},key=float):
        v=sorted((V[x] for x in V if x.split(',')[0]==p),key=lambda t:t['cells']);d=100*(v[-1]['ordinary_over_typical']-v[0]['ordinary_over_typical']);g=100*(v[-1]['ours_over_typical'][0]-v[0]['ours_over_typical'][0]);B['whole_histories_as_grown'][p]=dict(cells=[v[0]['cells'],v[-1]['cells']],lead=[[100*t for t in v[0]['ours_over_typical']],[100*t for t in v[-1]['ours_over_typical']]],ordinary=[100*v[0]['ordinary_over_typical'],100*v[-1]['ordinary_over_typical']],share=(g/d,100*(v[0]['ours_over_typical'][1]**2+v[-1]['ours_over_typical'][1]**2)**.5/d))
    # ---- 5. the control: what is left of the growth if longer pasts go on taking
    R['growth, less the fall with length']=dict(growth=J['keeping_up']['growth_of_the_lead'],falls={z:G[z]['fall_with_length'] for z in w.SIZES+('longer pasts',)})
    # ---- 6. were the runs long enough? the later half of each run less the earlier half, at the lengths that are read
    def drift(names,lo,hi):
        d=[]
        for n in names:
            v=w.read(n);k=len(v)//2;ok=(v[:,0]>=lo)&(v[:,0]<=hi);e,l=ok.copy(),ok.copy();e[k:]=False;l[:k]=False
            if e.sum()>=10 and l.sum()>=10:d.append(v[l,1].mean()-v[e,1].mean())
        return dict(later_less_earlier=w.mean(d),runs=len(d))
    R['were the runs long enough']={**{z:drift([f'{z}_{r}' for r in range(w.RUNS)],*G[z]['read_at_pasts_of']) for z in w.SETS},'the last test again':drift([f'again_{r}' for r in range(RUNS)],lo,9)}
    r=[v[(v[:,0]>=4)&(v[:,0]<=6.01),1].mean()-G['longer pasts']['typical']['points'] for v in (w.read(f'longer pasts_{r}') for r in range(w.RUNS)) if ((v[:,0]>=4)&(v[:,0]<=6.01)).sum()>=10];R['448 cells at pasts of 4 to 6, from the runs that are 2.6 times as long']=dict(lead=w.mean(r),runs=len(r),as_scored=G['448']['lead'])
    # ---- 7. from the far side. Runs that began much too far across, beside the scored ones, over the later half of each and at the lengths that are read
    J7={**{z:([f'far_{z}_{r}' for r in range(4)],[f'{z}_{r}' for r in range(w.RUNS)],HOLD,(4,6.01),G[z]['typical']['points']) for z in w.SIZES},**{f'the last test, price of sites {k}':([f'far_last_{k}_{r}' for r in range(4)],[f'again_{r}' for r in range(RUNS)] if k=='off' else [],9,(1250/474,9),G[Z]['typical']['points']) for k in('off','on')}}
    with w.Pool(4) as p:F=dict(zip([n for v in J7.values() for n in v[0]],p.map(w.read,[n for v in J7.values() for n in v[0]])))
    f7=R['from the far side']={}
    for z,(far,near,hold,(lo,hi),T) in J7.items():
        v=[F[n] for n in far];half=lambda q:q[len(q)//2:];pick=lambda q:q[(q[:,0]>=lo)&(q[:,0]<=hi),1];x=[pick(half(q[hold:])) for q in v];x=[t.mean()-T for t in x if len(t)>=10];cut=[np.array_split(q[hold:,1]-T,8) for q in v]
        o=f7[z]=dict(lead_while_held_far=float(np.mean([q[:hold,1].mean()-T for q in v])),lead_after=w.mean(x),runs_read=len(x),each_run=[float(t) for t in x],path_in_eighths_mean_of_runs=[float(np.mean([c[i].mean() for c in cut])) for i in range(8)],path_in_eighths_each_run=[[float(t.mean()) for t in c] for c in cut])
        if near:u=[pick(half(w.read(n))) for n in near];o['from the near side']=w.mean([t.mean()-T for t in u if len(t)>=10])
    json.dump(R,open(f'{w.HERE}/after.json','w'),indent=1,default=float);print(json.dumps(R,indent=1,default=float))
