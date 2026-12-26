"""The frozen test of LOOSE_END.md.
python loose.py scratch check|grid|space|small|score      grid and space: four or five minutes each on four cores"""
import sys,os,json,subprocess
from collections import defaultdict
from multiprocessing import Pool
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));OUT,MODE=os.path.abspath(sys.argv[1]),sys.argv[2]
# dimension, width, weight of a tie, how, start, warm-up, readings, gap, run
G3=[(3,L,1,1,s,w,k,g,r) for L,w,k,g in((40,800,100,6),(20,3000,400,5),(10,5000,500,5)) for s in(0,1) for r in(0,1)]
G4=[(4,L,1,1,s,w,k,g,r) for L,w,k,g in((18,300,40,5),(12,1200,150,5),(6,4000,400,5)) for s in(0,1) for r in(0,1)]
G2=[(2,L,1,1,s,w,k,g,0) for L,w,k,g in((256,1500,60,10),(128,4000,200,10),(64,8000,400,10),(32,16000,800,10)) for s in(0,1)]
LOW=[(3,L,.2,1,s,w,k,5,0) for L,w,k in((40,200,40),(20,600,100),(10,2000,300)) for s in(0,1)]
SELF=[(3,L,1,0,0,w,k,g,0) for L,w,k,g in((20,100000,200,300),(10,100000,1000,100))]
GRID=G3+G4+G2+LOW+SELF
SPACE=[(n,m,old,r) for n,m in((2010,320),(963,160),(448,80)) for old in(0,1) for r in range(4)];WARM={2010:(7000,60,60),963:(10000,60,120),448:(16000,60,200)}
FIRST='5 '+' '.join(str(v) for i in range(5) for v in range(5) if v!=i)+'\n'
def grid(j):
    d,L,w,how,s,warm,k,g,r=j;o=subprocess.run([f'{OUT}/loose_grid',*map(str,(d,L,w,how,s,warm,k,g,2612+1000*d+10*L+s+100*r+(7 if w<1 else 0)+(3 if not how else 0)))],capture_output=True,text=True,check=True).stdout.split();return [*map(float,o)]
def space(j):# odd runs begin from an ordinary space with one tree over it, even ones from the smallest space, blank
    from scipy.spatial import ConvexHull
    n,m,old,r=j;warm,k,every=WARM[n];seed=26190000+n*10+old*5+r
    if r%2:x=np.random.default_rng(seed).normal(size=(m,4));c=ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices;first=f'{len(c)} '+' '.join(map(str,c.ravel()))+'\n'
    q=subprocess.run([f'{OUT}/loose_space',f'cells={n}',f'sites={m}',f'things={-1 if r%2 else 1}',f'rooted={old}',f'warm={warm}',f'every={every}',f'readings={k}',f'seed={seed}',f'most={m+max(8,m//20)}','nu=-.7','mu=2.1','wait=1e8'],input=first if r%2 else FIRST,capture_output=True,text=True)
    if q.returncode:return dict(error=q.stderr[-200:])
    t=np.array([list(map(float,l.split()[1:])) for l in q.stderr.splitlines() if l.startswith('t ')]);z=np.array([list(map(float,l.split())) for l in subprocess.run([f'{OUT}/reach'],input=q.stdout,capture_output=True,text=True,check=True).stdout.splitlines()]);assert (z[:,0]==n).all() and (z[:,1]==m).all() and len(t)==len(z)==k
    return dict(hold=float(t[:,0].mean()),largest=float(t[:,1].mean()),distance=float(z[:,2].mean()),crowd=float(z[:,3].mean()))
def small():# every space of at most 8 sites with every set of ties: does a blank world begin, how many states are left, and is there one equation at every site?
    sys.argv=['combined.py',OUT];sys.path.insert(0,HERE);import combined as c;R={}
    for N in(7,8):
        st={};E=defaultdict(list)
        for l in subprocess.run([f'{OUT}/loose',str(N)],capture_output=True,text=True,check=True).stdout.splitlines():
            x=l.split()
            if x[0]=='n':st[int(x[1])]=tuple(map(int,x[2:]))
            else:E[int(x[1])].append((int(x[2]),int(x[3]),tuple(map(int,x[4:]))))
        F=defaultdict(int)
        for i in E:
            for k,j,_ in E[i]:F[i,j]+=1
        assert all(j not in E or F[i,j]*st[j][3]==F[j,i]*st[i][3] for i,j in F);c.DATA={(N,1):(st,E)}
        for name,cost,g in(('what its steps weigh, without pattern','back',c.ONE),('what its steps weigh, all alike','back',{k:1 for k in range(1,7)}),('control: its share of the open walls','walls',c.ONE)):y=c.solve((N,1,'site',cost,g));R[f'{N} sites | {name}']=dict(begins=bool(y[0]),left=y[1],of=y[2]);print(N,name,R[f'{N} sites | {name}'],flush=True)
    return R
def shape(C,d,L,a,m2=0):# how the extra chance falls between a, 2a and 4a, against a field without mass on the same grid
    k=2-2*np.cos(2*np.pi*np.arange(L)/L);S=0
    for i in range(d):S=S+k.reshape([-1 if q==i else 1 for q in range(d)])
    S=S+m2;z=S.flat[0]==0
    if z:S.flat[0]=1
    P=1/S
    if z:P.flat[0]=0
    g=np.fft.ifftn(P).real[(slice(None),)+(0,)*(d-1)];f=lambda x:(x[a]-x[2*a])/(x[2*a]-x[4*a]);return f(g) if C is None else f(np.concatenate([[1],C]))
def score():
    A={tuple(k):v for k,v in json.load(open(f'{OUT}/grid.json'))};Z={tuple(k):v for k,v in json.load(open(f'{OUT}/space.json'))};R={}
    def reach(name,J,value):
        sizes=sorted({j[1] if len(j)==9 else j[0] for j in J});m={};far=0
        for L in sizes:
            v={s:np.mean([value(j) for j in J if (j[1] if len(j)==9 else j[0])==L and (j[4] if len(j)==9 else j[3]%2)==s]) for s in(0,1)};m[L]=float(np.mean(list(v.values())));far=max(far,abs(v[0]-v[1])/m[L])
        a,b=m[sizes[-2]],m[sizes[-1]];R[name]=dict(largest_tree=m,starts_differ_by=float(far),answer='not decided: the two starts differ' if far>.25 else 'goes on without end' if b>.8*a else 'ends at some distance' if b<a/3 else 'not decided')
    big=lambda j:A[j][1]
    reach('three dimensions',G3,big);reach('four dimensions',G4,big);reach('two dimensions',G2,big);reach('three dimensions, a tie counts 0.2',LOW,big)
    ok=[j for j in SPACE if 'error' not in Z[j]];R['runs of changing space that failed']=[(j,Z[j]) for j in SPACE if 'error' in Z[j]]
    for old in(0,1):reach('changing space, '+('who started is remembered' if old else 'the rule'),[j for j in ok if j[2]==old],lambda j:Z[j]['largest'])
    R['by its own steps from blank']={j[1]:dict(largest_tree=A[j][1],expected=R['three dimensions']['largest_tree'][j[1]]) for j in SELF}
    R['shape']={}
    for d,L,a,J in((3,40,4,G3),(4,18,2,G4)):
        q=[shape(np.array(A[j][4:]),d,L,a) for j in J if j[1]==L];R['shape'][f'{d} dimensions']=dict(measured=float(np.mean(q)),error=float(np.std(q,ddof=1)/len(q)**.5),without_mass=float(shape(None,d,L,a)),with_a_mass_of_a_quarter=float(shape(None,d,L,a,1/16)))
    # the older distances were scored on the branch of the ticket
    M=json.loads(subprocess.run(['git','-C',HERE,'show','f97ffc771725b36ba83cdcdcbc5837cb21c38f26:./many.json'],capture_output=True,text=True,check=True).stdout);n0=lambda n:M['readings'][f'{n}, 0']['distance'][0];o=lambda n:M['ordinary'][str(n)][0];D={}
    for old in(0,1):x={n:np.mean([Z[j]['distance'] for j in ok if j[2]==old and j[0]==n]) for n in(448,963,2010)};D['who started is remembered' if old else 'the rule']=dict(distance={n:float(v) for n,v in x.items()},share_of_the_ordinary_pace=float(((x[2010]-x[448])-(n0(2010)-n0(448)))/((o(2010)-o(448))-(n0(2010)-n0(448)))),crowd_at_2010=float(np.mean([Z[j]['crowd'] for j in ok if j[2]==old and j[0]==2010])))
    R['distances']=D;R['small spaces']=T=json.load(open(f'{OUT}/small.json'));h=R['shape']['3 dimensions'];w=lambda k:R[k]['answer']=='goes on without end'
    g={'1 ties go on without end on a grid of three dimensions':w('three dimensions'),'2 and where space itself changes':w('changing space, the rule') and not R['runs of changing space that failed'],'3 the control ends':R['three dimensions, a tie counts 0.2']['answer']=='ends at some distance','4 its own steps get there from blank, within a tenth':all(abs(v['largest_tree']/v['expected']-1)<=.1 for v in R['by its own steps from blank'].values()),'5 a blank world begins, with one state and one equation at every place':all(v['begins'] and v['left']==1 for k,v in T.items() if 'control' not in k),'6 what is over falls like a field without mass, within a fifth':abs(h['measured']/h['without_mass']-1)<=.2 and h['error']<=.1*h['without_mass']}
    R=dict(passes=g,verdict='works, for what is held' if all(g.values()) else 'does not pass',**R);json.dump(R,open(f'{HERE}/loose.json','w'),indent=1);print(json.dumps(R,indent=1))
if __name__=='__main__':
    for o,d in(('loose_grid','.'),('loose_space','.'),('loose','.'),('exact','../on_paper/bench'),('reach','../on_paper')):
        if MODE in('check','small') or not os.path.exists(f'{OUT}/{o}'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{d}/{o}.cpp'],check=True)
    if MODE=='check':print({f'{d} dimensions, mass^2 {m}':round(float(shape(None,d,L,a,m)),3) for d,L,a in((3,40,4),(4,18,2)) for m in(0,1/64,1/16)})
    if MODE=='grid':
        with Pool(4) as p:json.dump(list(zip(GRID,p.map(grid,GRID,chunksize=1))),open(f'{OUT}/grid.json','w'))
    if MODE=='space':
        with Pool(4) as p:json.dump(list(zip(SPACE,p.map(space,SPACE,chunksize=1))),open(f'{OUT}/space.json','w'))
    if MODE=='small':json.dump(small(),open(f'{OUT}/small.json','w'))
    if MODE=='score':score()
