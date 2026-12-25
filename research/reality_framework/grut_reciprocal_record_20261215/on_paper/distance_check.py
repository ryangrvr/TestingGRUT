"""Checks of DISTANCE.md. Nothing is grown. The exact parts run by themselves. The readings need the spaces saved by two runs that were scored before.
python distance_check.py                                       the exact parts, a few seconds
python distance_check.py both_sides_scratch repaired_scratch   also the readings, half a minute on four cores. Writes distance.json"""
import os,sys,json,glob,subprocess,tempfile
from itertools import combinations as C
from collections import defaultdict,deque
from concurrent.futures import ThreadPoolExecutor as Pool
import numpy as np
from scipy.spatial import ConvexHull
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,os.path.join(HERE,'..','shortcuts'))
import count
def sphere(m,rng):x=rng.normal(size=(m,4));return ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices.tolist()
def walls(s):# neighbours through walls
    u=defaultdict(list);[u[frozenset(w)].append(i) for i,c in enumerate(s) for w in C(c,3)];nb=[[] for _ in s]
    for a,b in u.values():nb[a].append(b);nb[b].append(a)
    return nb
def reach(nb,a,inside=None):
    d={a:0};q=deque([a])
    while q:
        x=q.popleft()
        for y in nb[x]:
            if y not in d and (inside is None or y in inside):d[y]=d[x]+1;q.append(y)
    return d
rng=np.random.default_rng(8);some=[[sorted(c) for c in s] for s in count.shapes(7)]+[sphere(m,rng) for m in(20,60,120)]
for s in some:
    S=len(s);V=len({x for c in s for x in c});nb=walls(s);star=defaultdict(set);[star[x].add(i) for i,c in enumerate(s) for x in c]
    # 1. numbers of pieces, and with equal links the total curvature, are fixed by S and V
    n=[len({frozenset(x) for c in s for x in C(c,k)}) for k in(2,3)];assert n==[S+V,2*S];ring=defaultdict(int);[ring.__setitem__(frozenset(e),ring[frozenset(e)]+1) for c in s for e in C(c,2)];t=np.arccos(1/3);assert abs(sum(2*np.pi-t*k for k in ring.values())-(2*np.pi*V-(6*t-2*np.pi)*S))<1e-6
    # 2. two rulers. Cells at one site: walking through walls and staying at the site, never more than (cells there - 1) steps
    for v,c in star.items():a=min(c);d=reach(nb,a,c);assert set(d)==c and max(d.values())<=len(c)-1
    # within r steps through walls there are at most 2*3^r - 1 cells. 3. the mean distance is at least 3/4 (S/C)^(1/3) if at most C r^3 cells lie within r steps
    D=[reach(nb,a) for a in range(S)];top=max(max(d.values()) for d in D);n=[np.mean([sum(x<=r for x in d.values()) for d in D]) for r in range(top+1)]
    assert all(n[r]<=2*3**r-1 for r in range(top+1));k=max(n[r]/r**3 for r in range(1,top+1));mean=np.mean([sum(d.values())/S for d in D]);assert mean>=.75*(S/k)**(1/3)-1/S
print('exact parts hold on',len(some),'spaces')
if len(sys.argv)<3:sys.exit()
BOTH,REP=sys.argv[1:3];tmp=tempfile.mkdtemp();subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{tmp}/reach',f'{HERE}/reach.cpp'],check=True)
def read(L):return np.array([list(map(float,x.split())) for x in subprocess.run([f'{tmp}/reach'],input=''.join(L),capture_output=True,text=True,check=True).stdout.splitlines()])
def pick(files,k):# evenly over the second half of each run
    out=[]
    for f in sorted(files):l=open(f).readlines();l=l[len(l)//2:];out.append([l[i] for i in np.linspace(0,len(l)-1,k).astype(int)])
    assert out;return out
J={};line=lambda s:f'{len(s)} '+' '.join(str(x) for c in s for x in c)+'\n'
for S,V,k in((448,80,10),(963,160,8),(2010,320,5),(4144,640,3)):
    J['typical',S]=pick(glob.glob(f'{BOTH}/typical_{S}_*.txt'),k);J['one half of a history',S]=pick(glob.glob(f'{BOTH}/{S}_*.txt'),k);J['ordinary',S]=[[line(sphere(V,rng)) for _ in range(3)] for _ in range(k)]
    if S<4000:
        for w,name in(('old','whole histories, first wording'),('repaired','whole histories, repaired')):
            for a in('-5.5','-3'):J[f'{name}, {a}',S]=pick(glob.glob(f'{REP}/{w}, {a}, {S}_*.txt'),k)
with Pool(4) as p:R=dict(zip(J,p.map(lambda runs:[read(L) for L in runs],J.values())))
out={}
for (name,S),runs in R.items():
    e=lambda f:(lambda v:(float(np.mean(v)),float(np.std(v,ddof=1)/len(v)**.5)))([f(a) for a in runs]);n=lambda a,r:1+a[:,6:6+r].sum(1).mean()
    out.setdefault(name,{})[S]=dict(spaces=sum(map(len,runs)),crowd_at_a_site=e(lambda a:a[:,3].mean()),within={r:e(lambda a:n(a,r))[0] for r in(2,4,6,8,10,12)},from_6_to_12_steps=e(lambda a:n(a,12)/n(a,6)),busiest_percent=e(lambda a:100*a[:,5].mean())[0])
t=lambda x:float(f'{x:.4g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
json.dump(t(out),open(f'{HERE}/distance.json','w'),indent=1)
for name,v in out.items():print(f'{name:40s}','crowd',*['%.1f+-%.1f'%q['crowd_at_a_site'] for q in v.values()],'| 6 to 12 steps',*['%.1f+-%.1f'%q['from_6_to_12_steps'] for q in v.values()])
