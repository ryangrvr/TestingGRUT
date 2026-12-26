"""Do spaces through which things were passed on keep ordinary distances? The frozen test of TEST.md.
python passed.py scratch run      about a quarter of an hour on four cores
python passed.py scratch score    writes passed.json"""
import sys,os,json,subprocess
import numpy as np
from collections import Counter
from itertools import combinations as C
from concurrent.futures import ThreadPoolExecutor as Pool
from scipy.spatial import ConvexHull
HERE=os.path.dirname(os.path.abspath(__file__));OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];os.makedirs(OUT,exist_ok=True);sys.path.insert(0,f'{HERE}/../shortcuts');import count
SIZES={448:(80,200),963:(160,200),2010:(320,150),4144:(640,100),8412:(1280,60)}# cells: sites, readings of each run
THINGS=(0,1,2,4,8);RUNS=8;WARM,EVERY=8000,100;MEET,DRIFT=2.,2.;N=list(SIZES)
FIRST='5 0 1 2 3 0 1 2 4 0 1 3 4 0 2 3 4 1 2 3 4\n'
def sphere(m,rng):x=rng.normal(size=(m,4));c=ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices;return f'{len(c)} '+' '.join(map(str,c.ravel()))+'\n'
def jobs():return [(n,K,r) for n in reversed(N) for K in THINGS for r in range(RUNS)]
def go(j):
    n,K,r=j;m,k=SIZES[n];seed=26120000+1000*N.index(n)+100*THINGS.index(K)+r;q=subprocess.run([f'{OUT}/passed',f'cells={n}',f'sites={m}',f'things={K}',f'warm={WARM}',f'every={EVERY}',f'readings={k}',f'seed={seed}'],input=FIRST if r%2==0 else sphere(m,np.random.default_rng(seed)),capture_output=True,text=True)
    if q.returncode:return (*j,q.stderr[-200:])
    d=subprocess.run([f'{OUT}/reach'],input=q.stdout,capture_output=True,text=True,check=True).stdout;open(f'{OUT}/{n}_{K}_{r}.txt','w').write(d);return (*j,'')
AGAIN=[(2010,8,1),(963,8,6),(448,8,2)]# these three did not reach the counts asked for. Run again with other seeds and ten times the patience, before any distance was read
def again(j):
    n,K,r=j;m,k=SIZES[n];seed=26125000+1000*N.index(n)+100*THINGS.index(K)+r;q=subprocess.run([f'{OUT}/passed',f'cells={n}',f'sites={m}',f'things={K}',f'warm={WARM}',f'every={EVERY}',f'readings={k}',f'seed={seed}','wait=2e8'],input=FIRST if r%2==0 else sphere(m,np.random.default_rng(seed)),capture_output=True,text=True)
    if q.returncode:return (*j,q.stderr[-200:])
    open(f'{OUT}/{n}_{K}_{r}.txt','w').write(subprocess.run([f'{OUT}/reach'],input=q.stdout,capture_output=True,text=True,check=True).stdout);return (*j,'')
def read(n,K,r):return np.array([list(map(float,x.split())) for x in open(f'{OUT}/{n}_{K}_{r}.txt')])
def mean(x):x=np.array(x,float);return float(x.mean()),float(x.std(ddof=1)/len(x)**.5)
def exact():# free spaces of at most 7 sites, against the list of all of them, each weighed by its number of spanning trees to the power K
    def trees(s):
        V=max(map(max,s))+1;A=np.zeros((V,V))
        for c in s:
            for a,b in C(c,2):A[a,b]=A[b,a]=1
        return float(round(np.linalg.det((np.diag(A.sum(1))-A)[1:,1:])))
    sh=count.shapes(7);worst=0
    for K,nu in((0,-1.5),(1,1.5),(2,4.4),(4,10.),(8,21.)):
        w=Counter()
        for s,n in sh.items():v=len({x for c in s for x in c});w[v,len(s)]+=np.exp(-.3*len(s)-nu*v)*trees(s)**K/n
        f=lambda s:Counter({(int(a),int(b)):int(c) for a,b,c in map(str.split,subprocess.run([f'{OUT}/passed','exact=20000000',f'things={K}','mu=.3',f'nu={nu}','most=7',f'seed={s}'],capture_output=True,text=True,check=True).stdout.splitlines())})
        with Pool(4) as p:F=list(p.map(f,range(11,15)))
        T=sum(w.values());P={k:np.mean([a[k]/sum(a.values()) for a in F]) for k in w};worst=max(worst,max(abs(P[k]-w[k]/T) for k in w))
    return worst
def score():
    D={};S={}
    rng=np.random.default_rng(26129000);ordi={}
    for n in N:
        q=np.array([list(map(float,x.split())) for x in subprocess.run([f'{OUT}/reach'],input=''.join(sphere(SIZES[n][0],rng) for _ in range(120 if n<5000 else 40)),capture_output=True,text=True,check=True).stdout.splitlines()]);d=q[:,2]-100/3*np.log(q[:,0]/n);ordi[n]=(*mean(d),float(q[:,3].mean()))
        for K in THINGS:
            R=[read(n,K,r) for r in range(RUNS)];assert all((a[:,0]==n).all() and (a[:,1]==SIZES[n][0]).all() for a in R);x=[a[:,2].mean() for a in R];h=[a[len(a)//2:,2].mean()-a[:len(a)//2,2].mean() for a in R]
            D[n,K]=dict(distance=mean(x),far_less_near=float(np.mean(x[1::2])-np.mean(x[::2])),later_half_less_earlier=mean(h),crowd=mean([a[:,3].mean() for a in R]),from_6_to_12_steps=float(np.mean([(1+a[:,6:18].sum(1).mean())/(1+a[:,6:12].sum(1).mean()) for a in R])))
    def lead(n,K):a,b=D[n,K]['distance'],D[n,0]['distance'];return a[0]-b[0],(a[1]**2+b[1]**2)**.5
    G={n:(ordi[n][0]-D[n,0]['distance'][0],(ordi[n][1]**2+D[n,0]['distance'][1]**2)**.5) for n in N}
    def share(K,a,b):# points gained on typical space, as a share of what ordinary space gains. Typical space is in both, so the error is taken from the distances themselves
        x=D[b,K]['distance'][0]-D[a,K]['distance'][0];t=D[b,0]['distance'][0]-D[a,0]['distance'][0];o=ordi[b][0]-ordi[a][0];e=(D[a,K]['distance'][1]**2+D[b,K]['distance'][1]**2)**.5;f=(D[a,0]['distance'][1]**2+D[b,0]['distance'][1]**2)**.5;v=(x-t)/(o-t);return float(v),float((e**2+(1-v)**2*f**2)**.5/(o-t))
    pw=lambda K,a,b:((D[b,K]['distance'][0]-D[a,K]['distance'][0])/(100*np.log(b/a)),(D[a,K]['distance'][1]**2+D[b,K]['distance'][1]**2)**.5/(100*np.log(b/a)))
    out={}
    for K in THINGS[1:]:
        s,l=share(K,N[0],N[-1]),share(K,N[-2],N[-1]);below=all(v+3*e<1 for v,e in(s,l));above=all(v-3*e>1 for v,e in(s,l));near=s[1]<=.05 and l[1]<=.15 and all(abs(v-1)<=max(.1,2*e) for v,e in(s,l))
        out[K]=dict(share=s,share_of_the_last_doubling=l,answer='keeps up' if near else 'falls behind' if below else 'runs ahead' if above else 'unclear',power_each_doubling=[pw(K,a,b) for a,b in zip(N,N[1:])],leads=[lead(n,K) for n in N])
    po=[(ordi[b][0]-ordi[a][0])/(100*np.log(b/a)) for a,b in zip(N,N[1:])];gap={K:(float(np.mean(po[-2:])-np.mean([out[K]['power_each_doubling'][i][0] for i in(-2,-1)])),float(((D[N[-3],K]['distance'][1]**2+D[N[-1],K]['distance'][1]**2)**.5)/(100*np.log(N[-1]/N[-3])))) for K in THINGS[1:]}
    step=[gap[a][0]-gap[b][0]>3*(gap[a][1]**2+gap[b][1]**2)**.5 for a,b in zip(THINGS[1:],THINGS[2:])];more='each doubling of the things closes more of the gap' if all(step) else 'more things do not always close more of the gap'
    old={448:191.8,963:209.8,2010:223.9,4144:236.1};e=exact();gates={'1 the sampler matches the exact counts within 0.002, for 0, 1, 2, 4 and 8 things':e<.002,'2 the two kinds of start end within 2 points':all(abs(v['far_less_near'])<=MEET for v in D.values()),'3 the later half of the reading is within 2 points of the earlier half':all(abs(v['later_half_less_earlier'][0])<=DRIFT for v in D.values()),'4 with nothing passed on, typical space comes out as before, within 1 point':all(abs(D[n,0]['distance'][0]-v)<=1 for n,v in old.items())}
    ok=all(gates.values());return dict(gates={k:bool(v) for k,v in gates.items()},answers={K:v['answer'] if ok else 'not decided: a check failed' for K,v in out.items()},do_more_things_help=more if ok else 'not decided: a check failed',each=out,power_of_ordinary_space=po,gap_to_the_ordinary_power_over_the_last_two_doublings=gap,readings={f'{n}, {K}':v for (n,K),v in D.items()},ordinary={n:ordi[n] for n in N},lead_of_ordinary={n:G[n] for n in N},largest_miss_in_the_exact_check=e)
if __name__=='__main__':
    for o,src in(('passed',f'{HERE}/passed.cpp'),('reach',f'{HERE}/../on_paper/reach.cpp')):
        if not os.path.exists(f'{OUT}/{o}'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',src],check=True)
    if MODE=='run':
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,jobs()) if x[3]])
    if MODE=='again':
        with Pool(3) as p:print('still failed:',[x for x in p.map(again,AGAIN) if x[3]])
    if MODE=='score':
        THINGS=tuple(K for K in THINGS if all(os.path.exists(f'{OUT}/{n}_{K}_{r}.txt') for n in N for r in range(RUNS)));R=score();t=lambda x:float(f'{x:.5g}') if isinstance(x,(float,np.floating)) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else bool(x) if isinstance(x,np.bool_) else x
        json.dump(t(R),open(f'{HERE}/passed.json','w'),indent=1);print(json.dumps(t({k:R[k] for k in('gates','answers','do_more_things_help')}),indent=1))
