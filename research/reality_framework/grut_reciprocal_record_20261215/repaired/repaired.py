"""Do worlds under the repaired rule, "not twice while open", hold together, and do their distances keep more of the ordinary pace than under the old wording?
python repaired.py scratch power        what the rule would say, and how often. writes power.json here, before the freeze
python repaired.py scratch run          free worlds from short and long starts, spaces held at one moment from near and far starts under both wordings, typical spaces from both sides
python repaired.py scratch score        writes repaired.json here"""
import sys,os,json,subprocess
import numpy as np
from collections import Counter
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];QUICK=os.environ.get('QUICK');os.makedirs(OUT,exist_ok=True)
PRICES={'-5.5':(-5.5,-.05),'-3':(-3,0)}# only prices tested before. With each, a first guess at the price of cells
ALONE={'0':(0,.23)}# no price of sites at all: free worlds only, recorded and not scored
WORDINGS={'repaired':0,'old':1}
# space held at one moment: cells, sites, cells of history on each side for each cell of space, sweeps to settle, sweeps to read, readings, runs. The counts are those of ordinary spaces of 80, 160 and 320 sites, as in the last test
HELD={'448':(448,80,2.5,25000,45000,200,6),'963':(963,160,2.5,45000,55000,200,6),'2010':(2010,320,2.5,120000,80000,200,4)}
LONG={'448, twice':(448,80,5,50000,50000,200,6)}# the control: history twice as long
SIZES=tuple(HELD);CROWD=2e-3
FREE={500:(100000,400000,2),1000:(100000,400000,2),2000:(200000,400000,4),4000:(300000,300000,4)}# whole worlds with nothing held: sweeps to settle, to read, runs
if QUICK:HELD={k:(n//8,m//8+6,p,300,600,20,r) for k,(n,m,p,_,_,_,r) in HELD.items()};LONG={k:(n//8,m//8+6,p,300,600,20,r) for k,(n,m,p,_,_,_,r) in LONG.items()};FREE={k//4:(2000,2000,v[2]) for k,v in FREE.items()}
SETS={**HELD,**LONG}
def times(w,z):a,b=SETS[z][3:5];return (a,b) if w=='repaired' else (a*2//3,b//2)# sweeps to settle, sweeps to read. Worlds under the old wording forget about twice as fast
def plan():
    J=[];s=1 if QUICK else 27130000
    for a,(ka,kc) in PRICES.items():
        for w,ever in WORDINGS.items():
            for z,(n,m,p,_,_,k,runs) in SETS.items():
                warm,go_=times(w,z)
                for r in range(runs):s+=1;J.append((f'{w}, {a}, {z}_{r}',dict(cells=n,sites=m,past=round(p*n),ka=ka,kc=kc-.6*ever,ever=ever,crowd=(0,CROWD)[r%2],hold=100 if QUICK else 300,grow=300 if QUICK else 1500,sweeps=warm+go_,every=go_//k,seed=s)))
    for a,(ka,kc) in {**PRICES,**ALONE}.items():
        for n,(warm,go_,runs) in FREE.items():
            if a in ALONE and n==max(FREE):continue
            for r in range(runs if a in PRICES else 2):s+=1;J.append((f'free, {a}, {n}_{r}',dict(target=n,ka=ka,kc=kc,chain=(0,2)[r%2],warm=warm,sweeps=go_,every=(warm+go_)//600,quiet=1,src=4,seed=s)))
    return J
def cost(j):a=j[1];return (2*a['past'] if 'past' in a else a['target'])*(a['sweeps']+a.get('warm',0))
def go(j):
    with open(f'{OUT}/{j[0]}.txt','w') as o,open(f'{OUT}/{j[0]}.err','w') as e:return j[0],subprocess.run([f'{OUT}/world']+[f'{a}={b}' for a,b in j[1].items()],stdout=o,stderr=e).returncode
def sphere(m,rng):# random points on a round three-dimensional sphere, joined to their neighbours
    from scipy.spatial import ConvexHull
    x=rng.normal(size=(m,4));c=ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices;return f'{len(c)} '+' '.join(map(str,c.ravel()))+'\n'
FIRST='5 0 1 2 3 0 1 2 4 0 1 3 4 0 2 3 4 1 2 3 4\n'# the smallest space there is
def typical_jobs():return [((n,m),r,27130700+m+r) for n,m in sorted({v[:2] for v in SETS.values()}) for r in range(4)]
def typical(j):# from the smallest space, and from an ordinary one, which is much farther across
    (n,m),r,seed=j;q=subprocess.run([f'{OUT}/typical',f'cells={n}',f'sites={m}',f'warm={500 if QUICK else 8000}',f'every={20 if QUICK else 60}',f'readings={20 if QUICK else 300}',f'seed={seed}'],input=FIRST if r%2==0 else sphere(m,np.random.default_rng(seed)),capture_output=True,text=True);open(f'{OUT}/typical_{n}_{r}.txt','w').write(q.stdout);return f'typical_{n}_{r}',q.returncode
def far(lines):return np.array([list(map(float,x.split())) for x in subprocess.run([f'{OUT}/far'],input=''.join(lines),capture_output=True,text=True,check=True).stdout.splitlines()])
def read(name):# for each reading: sweep, sites in the whole world, 100 log of the distance. Every space must have exactly the counts asked for
    l=open(f'{OUT}/{name}.txt').readlines();q=far(l);j=dict(plan())[name];e=np.array([list(map(float,x.split())) for x in open(f'{OUT}/{name}.err') if x[0] in '-0123456789']);assert len(l)==len(q)==len(e) and (q[:,0]==j['cells']).all() and (q[:,1]==j['sites']).all();return np.c_[e[:,0],e[:,2],q[:,2]]
def ordinary(z):
    n,m=SETS[z][:2];rng=np.random.default_rng(27130900+m);q=far([sphere(m,rng) for _ in range(40 if QUICK else 200)]);d=q[:,2]-100/3*np.log(q[:,0]/n);return float(d.mean()),float(d.std()/len(d)**.5)
def mean(x):x=np.array(x,float);return float(x.mean()),float(x.std(ddof=1)/len(x)**.5)# over independent runs
# ---- the frozen rule. Everything about distance in points: 100 times the logarithm of one distance over another
LEVEL,MEET,DRIFT=1.,2.,2.# points: a lead has levelled off if it changes by less than this when history gets twice as long; how far apart the two sides may end; how far a run may drift
def share(L,e,G):d=G[-1]-G[0];return (L[-1]-L[0])/d,(e[0]**2+e[-1]**2)**.5/d
def keeps_up(L,e,G,flat):# as in the last two charters, but both halves of history are here, so there is no factor for the other half
    d=G[-1]-G[0];k,ke=share(L,e,G);most,me=L[-1]/d,e[-1]/d;late,le=(L[-1]-L[-2])/(G[-1]-G[-2]),(e[-2]**2+e[-1]**2)**.5/(G[-1]-G[-2])
    if most+3*me<1 and late+3*le<1:return 'falls behind'
    if k>=.8 and k+2*ke>=1 and ke<=.15:return 'keeps up' if flat else 'not yet known'
    return 'unclear'
def against_old(a,b):# shares with errors, repaired and old
    d,s=a[0]-b[0],(a[1]**2+b[1]**2)**.5
    return 'a larger share' if d>3*s else 'a smaller share' if d<-3*s else 'no clear difference'
def both(x):return x[0] if len(set(x))==1 else 'the prices differ: '+' / '.join(x)
APART,MET=.25,.15# free worlds: the starts begin at least this far apart in duration, and end within this
def free(a):# duration in rounds, mean space, and the busiest site's share of cells, from short and long starts
    out={};S={};N=[n for n in FREE if f'free, {a}, {n}_0' in dict(plan())]
    for n in N:
        q=[];b=[];runs=FREE[n][2] if a in PRICES else 2
        for r in range(runs):
            j=dict(plan())[f'free, {a}, {n}_{r}'];e=np.array([list(map(float,x.split())) for x in open(f'{OUT}/free, {a}, {n}_{r}.err') if x[0] in '0123456789']);q.append(e[e[:,0]>j['warm']]);b.append(e[:3,4].mean())
        two=lambda v:[float(np.mean(v[::2])),float(np.mean(v[1::2]))];d=two([v[:,4].mean() for v in q]);b=two(b);k=lambda i:float(np.mean([v[:,i].mean() for v in q]))
        S[n]=dict(began=b,began_apart=float(abs(np.log(b[1]/b[0]))),ended=d,ended_apart=float(abs(np.log(d[1]/d[0]))),each_run=[float(v[:,4].mean()) for v in q],halves=[[float(v[:len(v)//2,4].mean()),float(v[len(v)//2:,4].mean())] for v in q],duration=k(4),space=k(5),largest_space=k(6),busiest=k(7),sites=k(2),middle=k(8))
    f,g=S[N[0]],S[N[-1]];p=lambda k:[float(np.log(S[y][k]/S[x][k])/np.log(y/x)) for x,y in zip(N,N[1:])]
    out['settled']=all(v['began_apart']>=APART and v['ended_apart']<=MET for v in S.values())
    out['one_extended_body']=g['space']>=2*f['space'] and g['duration']>=1.15*f['duration'] and g['busiest']<=2/3*f['busiest']
    out['power_at_each_doubling']=dict(duration=p('duration'),space=p('space'),middle_distance=p('middle'));out['sizes']=S;return out
def finished(name):# a run that stopped early, or missed more than half its readings, has failed
    l=open(f'{OUT}/{name}.err').read().splitlines();return bool(l) and l[-1][:8]=='finished' and ('missed' not in l[-1] or int(l[-1].split('missed')[1])*2<=dict(plan())[name]['sweeps']//dict(plan())[name]['every'])
def score():
    import check
    failed=[j[0] for j in plan() if not finished(j[0])]
    if failed:return dict(gates={'0 every run finished':False},do_the_worlds_hold='not decided: a run failed',do_distances_keep_up='not decided: a run failed',against_the_old_wording='not decided: a run failed',failed=failed)
    st=1000000 if QUICK else 6000000;s0=27130400
    E={f'{f.__name__}, {k}':f(f'{OUT}/world',st,range(s0+20*i,s0+20*i+16),**k) for i,(f,k) in enumerate(((check.free,dict(ka=.5,kc=.5)),(check.free,dict(ka=-1,kc=.3)),(check.old,dict(ka=1.5,kc=.55)),(check.held,dict(ka=0,kc=.6)),(check.held,dict(ka=-1,kc=.4))))}
    names=[j[0] for j in plan() if j[0][:4]!='free'];TJ=typical_jobs()
    with Pool(4) as p:H=dict(zip(names,p.map(read,names)));O=dict(zip(SIZES,p.map(ordinary,SIZES)));tq=dict(zip([(n,r) for (n,_),r,_ in TJ],p.map(lambda j:far(open(f'{OUT}/typical_{j[0][0]}_{j[1]}.txt').readlines())[:,2].mean(),TJ)))
    T={}
    for n in {k[0] for k in tq}:t=[tq[n,r] for r in range(4)];T[n]=(*mean(t),float(np.mean(t[1::2])-np.mean(t[::2])))
    G=[O[z][0]-T[SETS[z][0]][0] for z in SIZES];R={}
    for a in PRICES:
        for w in WORDINGS:
            B={}
            for z,(n,m,p,_,_,k,runs) in SETS.items():
                warm,go_=times(w,z);q=[H[f'{w}, {a}, {z}_{r}'] for r in range(runs)];x=[v[v[:,0]>=warm,2].mean()-T[n][0] for v in q];l,e=mean(x);h=warm+go_/2;drift=mean([v[v[:,0]>=h,2].mean()-v[(v[:,0]>=warm)&(v[:,0]<h),2].mean() for v in q]);b=np.linspace(0,warm+go_,9)
                path=lambda s:[float(np.mean([v[(v[:,0]>u)&(v[:,0]<=t),2].mean()-T[n][0] for v in q[s::2]])) for u,t in zip(b,b[1:])]
                B[z]=dict(cells=n,sites=m,lead=(l,(e*e+T[n][1]**2)**.5),each_run_near_and_far_in_turn=x,far_less_near=float(np.mean(x[1::2])-np.mean(x[::2])),while_held_far=float(np.mean([v[v[:,0]<=0,2].mean()-T[n][0] for v in q[1::2]])),later_half_less_earlier=drift,sites_in_the_whole_world=float(np.mean([v[v[:,0]>=warm,1].mean() for v in q])),readings=int(np.mean([(v[:,0]>=warm).sum() for v in q])),path_near=path(0),path_far=path(1))
            L,e=[B[z]['lead'][0] for z in SIZES],[B[z]['lead'][1] for z in SIZES];x,y=mean(B['448, twice']['each_run_near_and_far_in_turn']),mean(B['448']['each_run_near_and_far_in_turn']);f=(x[0]-y[0],(x[1]**2+y[1]**2)**.5);flat=abs(f[0])+2*f[1]<LEVEL
            d=G[-1]-G[0];R[f'{w}, {a}']=dict(sets=B,share=share(L,e,G),least_favourable=(L[-1]/d,e[-1]/d),each_doubling=[((L[i+1]-L[i])/(G[i+1]-G[i]),(e[i]**2+e[i+1]**2)**.5/(G[i+1]-G[i])) for i in range(len(SIZES)-1)],change_when_history_is_twice_as_long=f,levelled_off=bool(flat),answer=keeps_up(L,e,G,flat))
    V={a:free(a) for a in PRICES};alone={a:free(a) for a in ALONE};every=[(k,z,v) for k,r in R.items() for z,v in r['sets'].items()];lead_of=lambda z:G[SIZES.index(z.split(',')[0])]
    g={'1 the engine matches the exact counts: free worlds, held spaces, and the old wording':all(v['agree']==v['compared'] for v in E.values()),
        '2 free worlds settle at every size: the starts begin at least 25% apart in duration and end within 15%':all(v['settled'] for v in V.values()),
        '3 the two sides meet where space is held: every far start is held farther across than ordinary space, and far and near end within 2 points':all(v['while_held_far']>lead_of(z) and abs(v['far_less_near'])<=MEET for _,z,v in every),
        '4 nothing drifts where space is held: the later half is within 2 points of the earlier half':all(abs(v['later_half_less_earlier'][0])<=DRIFT for _,_,v in every),
        '5 typical spaces from both sides agree within 1 point':all(abs(v[2])<=1 for v in T.values()),
        '6 there is something to keep up with: ordinary space gains at least 10 points':G[-1]-G[0]>=10}
    ok=all(g.values());hold={a:v['one_extended_body'] for a,v in V.items()};line=lambda x:x if ok else 'not decided: a check failed'
    body=both(['one extended body' if hold[a] else 'no extended body' for a in PRICES]);pace=both([R[f'repaired, {a}']['answer'] if hold[a] else 'no body' for a in PRICES]);old=both([against_old(R[f'repaired, {a}']['share'],R[f'old, {a}']['share']) if hold[a] else 'no body' for a in PRICES])
    return dict(gates={k:bool(v) for k,v in g.items()},do_the_worlds_hold=line(body),do_distances_keep_up=line(pace),against_the_old_wording=line(old),held=R,free=V,no_price_recorded_only=alone,lead_of_ordinary_space=dict(zip(SIZES,G)),typical={str(k):v for k,v in T.items()},exact=E)
STRAY=(.4,.45,.5);PULL=(6.8,14.2,23.6)# points: how far one held run strays from the next, from the pilots, taken on the large side, and the lead of ordinary space, from the last test
WANDER={500:.02,1000:.025,2000:.045,4000:.06}# how far the mean duration of one free run strays, as a share, from the pilots at 1,000 and 2,000 cells and the lengths here, taken on the large side
def chances():
    rng=np.random.default_rng(7);k=20000;out={};e=[s/HELD[z][-1]**.5 for s,z in zip(STRAY,HELD)]
    for new,old in((.27,.27),(.35,.27),(.45,.27),(.6,.27),(.8,.27),(1.,.27),(.2,.27)):
        c=Counter()
        for _ in range(k):
            L,M=([rng.normal(4+x*(g-PULL[0]),s) for g,s in zip(PULL,e)] for x in(new,old));flat=abs(f:=rng.normal(0,(e[0]**2+STRAY[0]**2/6)**.5))+2*(e[0]**2+STRAY[0]**2/6)**.5<LEVEL;c[keeps_up(L,e,PULL,flat)]+=1/k;c[against_old(share(L,e,PULL),share(M,e,PULL))]+=1/k
        out[f'true share {new} against {old}']={v:round(x,3) for v,x in sorted(c.items()) if x>.0005}
    ok=1.
    for n,w in WANDER.items():s=w*(2/(FREE[n][2]/2))**.5 if not QUICK else w;ok*=float((np.abs(rng.normal(0,s,k*5))<MET).mean())
    out['free worlds that do settle miss gate 2 by chance, both prices']=round(1-ok**2,4);ok=1.
    for s,v in zip(STRAY+(STRAY[0],),SETS.values()):r=v[-1];ok*=float((np.abs(rng.normal(0,s*(4/r)**.5,k*5))<MEET).mean()*(np.abs(rng.normal(0,2*s/r**.5,k*5))<DRIFT).mean())
    out['held spaces that have settled miss gate 3 or 4 by chance, all cases']=round(1-ok**4,4);return out
if __name__=='__main__':
    for o,src in(('world',f'{HERE}/world.cpp'),('far',f'{HERE}/../size/far.cpp'),('typical',f'{HERE}/../shortcuts/typical.cpp')):
        if MODE!='power' and not os.path.exists(f'{OUT}/{o}'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',src],check=True)
    if MODE=='power':R=chances();json.dump(R,open(f'{HERE}/power.json','w'),indent=1);print(json.dumps(R,indent=1))
    if MODE=='run':
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,sorted(plan(),key=lambda j:-cost(j))) if x[1]]+[x for x in p.map(typical,typical_jobs()) if x[1]])
    if MODE=='score':
        R=score();t=lambda x:(float(f'{x:.5g}') if x==x else None) if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
        json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{HERE}/repaired.json' if not QUICK else f'{OUT}/repaired.json','w'),indent=1);print(json.dumps({k:R[k] for k in('gates','do_the_worlds_hold','do_distances_keep_up','against_the_old_wording')},indent=1))
