"""Written after the freeze. python after.py scratch: reads raw networks and checks them without the engine's bookkeeping. Writes after.json."""
import sys,os,json,subprocess,itertools,collections
import numpy as np,scipy.sparse as sp
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT=sys.argv[1];os.makedirs(OUT,exist_ok=True)
for d in(3,4):subprocess.run(['g++','-O3','-march=native','-std=c++17',f'-DD={d}','-o',f'{OUT}/dump{d}',f'{HERE}/dump.cpp'],check=True)
def get(D,**k):
    o=subprocess.run([f'{OUT}/dump{D}']+[f'{a}={b}' for a,b in k.items()],capture_output=True,text=True,check=True).stdout.split('network\n');last=json.loads(o[0].splitlines()[-1])
    c=[[tuple(map(int,x.split(':'))) for x in l.split()] for l in o[1].splitlines()];return [[v for v,_ in x] for x in c],{v:t for x in c for v,t in x},last
def euler(faces):# faces of a closed shape, each a set of sites: number of pieces of each size, with alternating signs
    s=[set() for _ in range(len(faces[0]))]
    for f in faces:
        for k in range(1,len(f)+1):s[k-1].update(itertools.combinations(sorted(f),k))
    return sum((-1)**i*len(x) for i,x in enumerate(s))
def study(j):
    name,D,k=j;C,t,last=get(D,**k);T=k['T'];side=collections.defaultdict(list)
    for i,c in enumerate(C):
        for x in range(D+1):side[tuple(sorted(c[:x]+c[x+1:]))].append(i)
    R=dict(cells=len(C),sites=len(t),each_side_shared_by_two=all(len(v)==2 for v in side.values()),no_repeated_cell=len({tuple(sorted(c)) for c in C})==len(C))
    walls=collections.defaultdict(list);fold=0;n=0
    if k['layered']:
        spans=[{t[v] for v in c} for c in C];R['each_cell_joins_two_successive_moments']=all(len(s)==2 and (max(s)-min(s))%T in(1,T-1) for s in spans)
        for f,(a,b) in side.items():
            m={t[v] for v in f}
            if len(m)==1:
                m=m.pop();n+=1;out=[next(iter(spans[i]-{m})) for i in(a,b)];fold+=out[0]==out[1];walls[m].append(f)
        R['folded_share_of_walls']=fold/n
        if k['layered']==1:R['every_moment_is_one_piece_with_the_euler_number_of_a_sphere']=all(euler(w)==(2 if D==3 else 0) and pieces(w)==1 for w in walls.values()) and len(walls)==T
    A=sp.lil_matrix((len(C),len(C)))
    for a,b in side.values():A[a,b]=A[b,a]=1
    A=A.tocsr();P=sp.identity(len(C))*.5+A*(.5/(D+1));rng=np.random.default_rng(1);src=rng.integers(len(C),size=40);X=np.zeros((len(C),40));X[src,range(40)]=1;p=[]
    for s in range(101):
        if s in(30,100):p.append(X[src,range(40)].mean())
        X=P@X
    R['walk_from_anywhere']=float(-2*np.log(p[1]/p[0])/np.log(100/30));L=collections.defaultdict(set)# distance through links alone, between sites
    for c in C:
        for v in c:L[v].update(c)
    s=[];V=list(t)
    for o in rng.choice(V,10):
        d={int(o):0};q=collections.deque([int(o)])
        while q:
            v=q.popleft()
            for w in L[v]:
                if w not in d:d[w]=d[v]+1;q.append(w)
        s.append(np.mean(list(d.values())));assert len(d)==len(V)
    R['mean_links_between_sites']=[float(np.mean(s)),last['mean']];R['largest_share_of_sites_linked_to_one']=max(len(x)-1 for x in L.values())/len(V);return name,R
def pieces(w):
    p={}
    def find(x):
        while p.setdefault(x,x)!=x:x=p[x]
        return x
    for f in w:
        for v in f[1:]:p[find(v)]=find(f[0])
    return len({find(x) for x in list(p)})
one=dict(T=40,src=10,steps=80,pack=5,packed=150,warm=1000,sweeps=1000,every=100,layered=1);free=dict(T=8,src=10,steps=80,warm=3000,sweeps=1000,every=500,kb=0)
J=[('one-way order, 3',3,dict(one,target=16000,ka=1,kb=0,seed=27123301)),('one-way order, 4',4,dict(one,target=16000,ka=5.8,kb=.6,seed=27123302))]
J+=[(f'{n}, {D}, a={ka}',D,dict(free,layered=l,target=8000,ka=ka,seed=27123310+10*D+5*l+ka)) for D in(3,4) for l,n in((0,'no order'),(2,'birth order')) for ka in(0,5)]
if __name__=='__main__':
    with Pool(4) as p:R=dict(p.map(study,J))
    json.dump(R,open(f'{HERE}/after.json','w'),indent=1)
    for k,v in R.items():print(k,{a:([round(y,3) for y in b] if isinstance(b,list) else round(b,3) if isinstance(b,float) else b) for a,b in v.items()})
