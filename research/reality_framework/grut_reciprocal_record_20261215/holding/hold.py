"""Which part of the rule holds space at one instant better than chance does? Each part is switched off in turn, and the space that is left is set against typical random spaces with the same counts.
python hold.py scratch power        what the rule would say, and how often a settled world would miss a gate. writes power.json here, before the freeze
python hold.py scratch trial        ordinary and typical spaces of two dimensions, none of ours. writes trial.json here, before the freeze
python hold.py scratch start        is every start reached? prints no readings
python hold.py scratch run          the worlds
python hold.py scratch typical      typical and ordinary spaces with the same counts
python hold.py scratch score        writes hold.json here"""
import sys,os,json,subprocess,itertools
import numpy as np
from collections import Counter
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));LAST=f'{HERE}/../shortcuts';sys.path.insert(1,LAST)
import shortcuts as f# the last charter's reading, generator and errors, unchanged
OUT,MODE,QUICK=f.OUT,f.MODE,f.QUICK
A=dict(ka=-8,kc=-.7,clock=1);B=dict(ka=-5.5,kc=-.66,clock=1);NOLOT=dict(clock=0,kc=1.45)
# arm: settings, dimension of the cells, and for each size the sweeps to settle, the sweeps to score, and the two starts. A start is either a number of rounds to stretch to, or (sweeps, price of sites, how many times smaller) for a first stretch without a clock
C,S1=(500,-8,1),lambda t:(1500,2,t)# compact, and stretched
ARMS={'the rule':(A,4,{300:(20000,40000,4,8,1),500:(20000,40000,4,8,1),1000:(20000,40000,5,9,1),2000:(30000,40000,5.5,12,2),4000:(50000,40000,7,12,4),8000:(100000,60000,5.5,11,8),16000:(130000,60000,7,14,8)}),
    'no lottery':({**A,**NOLOT},4,{1000:(5000,40000,C,S1(1)),4000:(10000,40000,C,S1(4)),16000:(30000,40000,C,S1(8))}),
    'the rule, -5.5':(B,4,{4000:(60000,40000,8,17,4),8000:(110000,60000,8.5,20,8)}),
    'no lottery, -5.5':({**B,**NOLOT},4,{8000:(20000,40000,C,S1(8))}),
    'no price':(dict(ka=0,kc=-.38,clock=1),4,{500:(20000,40000,C,S1(1)),1000:(20000,40000,C,S1(1)),2000:(30000,40000,C,S1(2)),4000:(50000,40000,C,S1(4)),8000:(110000,40000,C,S1(8))}),
    'neither':(dict(ka=0,kc=1.67,clock=0),4,{1000:(10000,40000,C,S1(1)),4000:(20000,40000,C,S1(4))}),
    'rewriting':({**A,'once':0,'kc':.45},4,{1000:(5000,5000,C,S1(1)),4000:(5000,5000,C,S1(4)),16000:(5000,5000,C,S1(8))}),
    'cells of four':(dict(ka=-4,kc=-.2,clock=1),3,{1000:(15000,60000,10.5,15,1),2000:(15000,60000,14,19.5,1),8000:(30000,90000,20.5,25.5,8)})}
if QUICK:ARMS={k:(a,d,{n:(z[n][0]//100,z[n][1]//100,*z[n][2:]) for n in list(z)[:2]}) for k,(a,d,z) in ARMS.items()}
def plan():
    J=[];s=1 if QUICK else 27125300
    for k,(a,d,z) in ARMS.items():
        for n,(w0,w,*st) in z.items():
            for t in(1,2):
                s+=1;x=st[t-1];how=dict(goal=x,thin=st[2],longka=3 if d==3 else 2) if a['clock'] and not isinstance(x,tuple) else dict(long=x[0],longka=x[1],thin=x[2])
                J.append((f'{k}_{n}_{t}',d,dict(a,target=n,warm=w0,sweeps=w,every=max(1,w//(10 if QUICK else 150)),src=2,steps=80,seed=s,shape=1,**how)))
    return J
def go(j,probe=0):
    with open(f'{OUT}/{j[0]}.jsonl','w') as o,open(f'{OUT}/{j[0]}.err','w') as e:return j[0],subprocess.run([f'{OUT}/write{j[1]}']+[f'{a}={b}' for a,b in j[2].items()]+(['probe=1'] if probe else []),stdout=o,stderr=e).returncode
# ---- spaces. Space at the widest moment, by a reading that needs no clock: a cell stands halfway between its earliest and its latest place along chains of writing
load=lambda k,n,t:[x for x in map(json.loads,open(f'{OUT}/{k}_{n}_{t}.jsonl')) if not x['warm']]
def lines(k,n,t,what='chain'):d=ARMS[k][1];return [f"{len(x[what])//d} "+' '.join(map(str,x[what]))+'\n' for x in load(k,n,t)]
def whole(x):# one piece, with every side shared by exactly two cells
    c=np.array(x['chain']).reshape(-1,4);return x['parts'][1]==1 and set(Counter(tuple(sorted(s)) for y in c for s in itertools.combinations(y,3)).values())=={2}
def flat(l):
    one=lambda l:subprocess.run([f'{OUT}/flat','read'],input=''.join(l),capture_output=True,text=True,check=True).stdout.splitlines()
    with Pool(4) as p:return np.array([list(map(float,x.split())) for part in p.map(one,[l[i:i+20] for i in range(0,len(l),20)]) for x in part])
measure=lambda k,l:(f.measure if ARMS[k][1]==4 else flat)(l)
def counts(k,q):n,m=q[:,:2].mean(0);return (int(round(n)),int(round(m))) if ARMS[k][1]==4 else (2*int(round(n/2)),int(round(n/2))+2)
def circle(p,rng):
    from scipy.spatial import ConvexHull
    x=rng.normal(size=(p,3));c=ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices;return f'{len(c)} '+' '.join(map(str,c.ravel()))+'\n'
def typical(j):
    name,d,start,n,m,seed=j
    if d==4:return f.typical((name,start,n,m,seed))
    r=subprocess.run([f'{OUT}/flat',f'warm={300 if QUICK else 3000}','every=60',f'readings={20 if QUICK else 150}',f'seed={seed}'],input=start,capture_output=True,text=True)
    if r.returncode:return name,r.stderr
    open(f'{OUT}/typical_{name}.txt','w').write(r.stdout);return name,0
# ---- the frozen rule. x: share of the rule's own lead that is left, at the same number of cells. e: its error
def part(x,e):
    if e>.2:return 'unclear'
    if x+2*e<.5:return 'holds'
    if x-2*e>1 and x>=1.25:return 'works against'
    if x>=.8:return 'not needed'
    return 'helps' if x+2*e<1 else 'unclear'
def joint(a,b):return a if a==b else 'helps' if {a,b}=={'holds','helps'} else 'not needed' if {a,b}=={'not needed','works against'} else 'unclear'# the lottery is judged at two prices
def there(w,e):return 'unclear' if e>.1 else 'held there too' if w-.2>3*e else 'not held there' if w+2*e<.2 else 'unclear'# for cells of four sites. w: how far space has gone on the way from typical (0) to ordinary (1)
def headline(g,p):
    if not all(g):return 'not decided: a check failed'
    if p['lottery']=='holds':return 'the lottery holds space'
    if p['lottery']=='helps':return 'the lottery does part of the holding'
    if p['lottery']=='unclear':return 'unclear'
    return 'not the lottery'+(': the holding comes with the parts that make a large whole space at all' if p['price']=='needed for space to grow' and p['writing once']=='needed for one whole space' else '')
def chances():
    rng=np.random.default_rng(5);k=20000;out={};tell={};KINDS=('holds','helps','not needed','works against','unclear');SHARES=(0,.25,.4,.5,.65,.8,1,1.25,1.5)
    for F,s in((6.5,.6),(5.5,.6)):
        for x in SHARES:
            c=Counter()
            for _ in range(k):a,b=rng.normal(x*F,s),rng.normal(F,s);e=((s/b)**2+(a*s/b**2)**2)**.5;c[part(a/b,e)]+=1/k
            tell[F,x]=c;out[f"one price, the rule's lead {F}, share really left {x}"]={v:round(c[v],3) for v in KINDS if c[v]>.0005}
    for x in SHARES:
        c=Counter()
        for a in KINDS:
            for b in KINDS:c[joint(a,b)]+=tell[6.5,x][a]*tell[5.5,x][b]
        out[f'both prices, share really left {x}']={v:round(c[v],3) for v in KINDS if c[v]>.0005}
    from math import erf
    sd=.6;p=lambda g,s:1-erf(g/s/2**.5);miss=1-((1-p(GATE['starts'],sd*2**.5))*(1-p(GATE['halves'],sd*2**.5)))**len(USED);return dict(answers=out,chance_that_settled_worlds_miss_a_settling_gate=round(miss,4))# .6 points: how much the mean of one long run wandered in the last charters
GATE=dict(starts=3,halves=2.5)# points: how far the leads of the two starts may differ, and of the two halves of the runs, both starts together
USED=[('the rule',4000),('the rule',8000),('the rule',16000),('no lottery',16000),('the rule, -5.5',4000),('the rule, -5.5',8000),('no lottery, -5.5',8000),('cells of four',8000)]# what the verdict rests on
def score():
    import exact
    E=exact.all_switches(f'{OUT}/write4') if not QUICK else {};rng=np.random.default_rng(8);k=6 if QUICK else 60;far,busy=f.far,f.busy
    q=[f.measure([f.line(f.ball(p,rng)) for _ in range(k)]) for p in(8,11,16,24,36,55,85,125,185,250)];round4=np.polyfit([np.log(x[:,0]).mean() for x in q],[far(x).mean() for x in q],3)
    q=[flat([circle(p,rng) for _ in range(k)]) for p in(60,100,170,280,450,700)];round3=np.polyfit([np.log(x[:,0]).mean() for x in q],[far(x).mean() for x in q],3)
    G={}
    for a,(b,d,z) in ARMS.items():
        for n in z:
            if a=='rewriting':r=sum((load(a,n,t) for t in(1,2)),[]);G[a,n]=dict(cells=float(np.mean([x['parts'][0] for x in r])),pieces=float(np.mean([x['parts'][1] for x in r])),share_one_whole_space=float(np.mean([whole(x) for x in r])));continue
            P=[measure(a,lines(a,n,t)) for t in(1,2)];n3,n0=counts(a,np.concatenate(P));L=f.at(P,n3,n0,far);t=[measure(a,open(f'{OUT}/typical_{a}_{n}_{s}.txt').readlines()) for s in('ours','ordinary')];T=f.mean([far(x) for x in t]);H,U=f.at(P,n3,n0,busy),f.mean([busy(x) for x in t])
            Q=np.concatenate(P);X=lambda p:np.stack([np.log(p[:,0]/n3),np.log(p[:,1]/n0)],1);c=np.linalg.lstsq(np.c_[np.ones(len(Q)),X(Q)],far(Q),rcond=None)[0];y=[100*(far(p)-X(p)@c[1:]-T[0]) for p in P];w=[list(map(json.loads,open(f'{OUT}/{a}_{n}_{t}.jsonl')))[:2] for t in(1,2)]
            o=float(np.polyval(round4 if d==4 else round3,np.log(n3)));G[a,n]=dict(cells=n3,sites=n0,distance=dict(ours=float(np.exp(L[0])),typical=float(np.exp(T[0])),ordinary=float(np.exp(o))),lead=(100*(L[0]-T[0]),100*(L[1]**2+T[1]**2)**.5),ordinary_over_typical=100*(o-T[0]),busiest_over_typical=(100*(H[0]-U[0]),100*(H[1]**2+U[1]**2)**.5),
                starts_apart=float(y[0].mean()-y[1].mean()),halves_apart=float(np.mean([v[:len(v)//2].mean()-v[len(v)//2:].mean() for v in y])),fifths=[[float(v.mean()) for v in np.array_split(x,5)] for x in y],typical_starts_apart=100*float(far(t[0]).mean()-far(t[1]).mean()),space_began_at=[float(np.mean([v['parts'][0] for v in x])) for x in w],space_ended_at=[float(x[:,0].mean()) for x in P])
            if b['clock']:V=[measure(a,lines(a,n,t,'shape')) for t in(1,2)];v=f.at(V,n3,n0,far);G[a,n]['lead_at_the_widest_moment_of_the_lottery']=(100*(v[0]-T[0]),100*(v[1]**2+T[1]**2)**.5)
    def own(a,n):# the rule's own lead at n cells, on a straight line in the logarithm of the cells between the two sizes around it
        z=[G[a,m] for m in ARMS[a][2]];i=max(1,min(len(z)-1,sum(x['cells']<n for x in z)));u,v=z[i-1],z[i];h=np.log(n/u['cells'])/np.log(v['cells']/u['cells']);return u['lead'][0]*(1-h)+v['lead'][0]*h,((u['lead'][1]*(1-h))**2+(v['lead'][1]*h)**2)**.5,0<=h<=1
    left={}
    for a,b in(('no lottery','the rule'),('no lottery, -5.5','the rule, -5.5'),('no price','the rule'),('neither','the rule')):
        for n in ARMS[a][2]:x=G[a,n];F,s,inside=own(b,x['cells']);l,r=x['lead'];e=((r/F)**2+(l*s/F**2)**2)**.5;left[a,n]=dict(cells=x['cells'],lead=l,error=r,the_rules_own_lead=F,its_error=s,share_left=l/F,share_error=e,inside_the_sizes_run=bool(inside),answer=part(l/F,e))
    grows={}
    for a in('the rule','no price','no lottery','neither'):
        z=sorted(ARMS[a][2]);y=np.array([G[a,n]['cells'] for n in z],float);grows[a]=float(np.polyfit(np.log(z),np.log(y),1)[0])
    big=lambda a:max(ARMS[a][2]);lot=[left['no lottery',big('no lottery')]['answer'],left['no lottery, -5.5',big('no lottery, -5.5')]['answer']];W=[G['rewriting',n]['share_one_whole_space'] for n in ARMS['rewriting'][2]]
    parts=dict(lottery=joint(*lot),price='needed for space to grow' if grows['no price']<.5*grows['the rule'] else left['no price',big('no price')]['answer'],writing_once='needed for one whole space' if max(W)<.05 else 'space stays whole without it');parts['writing once']=parts.pop('writing_once')
    v=G['cells of four',big('cells of four')];parts['with cells of four sites']=there(v['lead'][0]/v['ordinary_over_typical'],abs(v['lead'][1]/v['ordinary_over_typical']))
    U=[(a,n) for a,n in USED if (a,n) in G];top=G['the rule',big('the rule')]['lead'];g={'1 the engine matches exact counts for every switch: 10 ratios, each within 4 standard errors or 1%':all(abs(x['measured']-x['exact'])<max(4*x['error'],.01*x['exact']) for v in E.values() for x in v),
        '2 the worlds the verdict rests on have settled: leads from two unlike starts agree within 3 points, and the two halves of the runs within 2.5':all(abs(G[u]['starts_apart'])<=GATE['starts'] and abs(G[u]['halves_apart'])<=GATE['halves'] for u in U),
        '3 the rule itself is held again: at the largest size its lead is more than 3, by more than three standard errors':top[0]-3>3*top[1],
        '4 typical spaces from two unlike starts agree within 2 points everywhere':all(abs(x['typical_starts_apart'])<=2 for x in G.values() if 'lead' in x),
        '5 the lottery is compared inside the sizes run':all(left[a,big(a)]['inside_the_sizes_run'] for a in('no lottery','no lottery, -5.5'))}
    return dict(gates={k:bool(v) for k,v in g.items()},verdict=headline(list(g.values()),parts),parts=parts,share_of_the_lead_left={f'{a}, {n}':v for (a,n),v in left.items()},space_grows_as_this_power_of_the_world=grows,readings={f'{a}, {n}':v for (a,n),v in G.items()},exact=E)
if __name__=='__main__':
    if MODE!='power':
        for o,s,w in(('write4','write.cpp',['-DD=4']),('write3','write.cpp',['-DD=3']),('flat','flat.cpp',[]),('typical',f'{LAST}/typical.cpp',[]),('measure',f'{LAST}/measure.cpp',[])):
            if not os.path.exists(f'{OUT}/{o}'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w',*w,'-o',f'{OUT}/{o}',s if '/' in s else f'{HERE}/{s}'],check=True)
    if MODE=='power':R=chances();json.dump(R,open(f'{HERE}/power.json','w'),indent=1);print(json.dumps(R,indent=1))
    if MODE=='trial':
        rng=np.random.default_rng(7);R={}
        with Pool(4) as p:
            o={m:[circle(m,rng) for _ in range(40)] for m in(60,130,200,270,500)};print('failed spaces:',[x for x in p.map(typical,[(f'trial_{m}_{t}',3,x,2*m-4,m,10*m+i) for m in o for i,(t,x) in enumerate((('ordinary',o[m][0]),('ring',f'{2*m-4} '+' '.join(f'{h} {i} {2+(i-1)%(m-2)}' for i in range(2,m) for h in(0,1))+chr(10))))]) if x[1]])
        for m in o:q=flat(o[m]);t=[flat(open(f'{OUT}/typical_trial_{m}_{x}.txt').readlines()) for x in('ordinary','ring')];R[2*m-4]=dict(ordinary=round(float(q[:,2].mean()),2),typical_from_two_starts=[round(float(x[:,2].mean()),2) for x in t],ordinary_over_typical=round(100*float(f.far(q).mean()-np.mean([f.far(x).mean() for x in t])),1),busiest_ordinary_over_typical=round(100*float(f.busy(q).mean()-np.mean([f.busy(x).mean() for x in t])),1))
        import flat_count;K={}
        for m in(6,7):
            h=flat_count.lists(m);N=sum(h.values());b=flat_count.start(m);o=subprocess.run([f'{OUT}/flat','warm=100','every=3','readings=2000000','tally=1'],input=f'{len(b)} '+' '.join(str(v) for c in b for v in c),capture_output=True,text=True,check=True).stdout;g={tuple(map(int,l.split()[:-1])):int(l.split()[-1])/2e6 for l in o.splitlines()};assert set(g)==set(h);K[f'{m} sites']=dict(labelled_spaces=N,kinds=len(h),largest_misfit_percent=round(100*max(abs(g[k]*N/h[k]-1) for k in h),2))
        R=dict(two_dimensional_spaces_by_number_of_triangles=R,generator_against_a_full_list=K);json.dump(R,open(f'{HERE}/trial.json','w'),indent=1);print(json.dumps(R,indent=1))
    cost=lambda j:-j[2]['target']**1.3*(j[2]['warm']+j[2]['sweeps'])*(3 if not j[2]['clock'] else .3 if j[1]==3 else 1)
    if MODE=='start':
        with Pool(4) as p:print('starts not reached:',[x for x in p.map(lambda j:go(j,1),[j for j in plan() if 'goal' in j[2]]) if x[1]])
    if MODE=='run':
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,sorted(plan(),key=cost)) if x[1]])
    if MODE=='typical':
        J=[];rng=np.random.default_rng(6);s=1 if QUICK else 27125500
        for a,(b,d,z) in ARMS.items():
            if a=='rewriting':continue
            for n in z:
                x=sum((lines(a,n,t) for t in(1,2)),[]);q=measure(a,x);n3,n0=counts(a,q);i=int(np.argmin(abs(np.log(q[:,0]/n3))+abs(np.log(q[:,1]/n0))))
                for t,y in(('ours',x[i]),('ordinary',f.line(f.ball(max(8,int(round(n3/6))),rng)) if d==4 else circle(n0,rng))):s+=1;J.append((f'{a}_{n}_{t}',d,y,n3,n0,s))
        with Pool(4) as p:print('failed spaces:',[x for x in p.map(typical,J) if x[1]])
    if MODE=='score':
        R=score();t=lambda x:float(f'{x:.5g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
        json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{OUT if QUICK else HERE}/hold.json','w'),indent=1);print('done' if QUICK else json.dumps(dict(gates=R['gates'],verdict=R['verdict'],parts=R['parts']),indent=1))
