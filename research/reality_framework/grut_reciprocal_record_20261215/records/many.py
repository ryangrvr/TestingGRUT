"""With many things remembered, does space become ordinary? The frozen test of MANY.md.
python many.py scratch run      about 25 minutes on four cores
python many.py scratch score    writes many.json"""
import sys,os,json,subprocess
import numpy as np
from collections import Counter
from itertools import combinations as C
from concurrent.futures import ThreadPoolExecutor as Pool
from scipy.spatial import ConvexHull
HERE=os.path.dirname(os.path.abspath(__file__));OUT=os.path.abspath(sys.argv[1]);MODE=sys.argv[2];os.makedirs(OUT,exist_ok=True);sys.path.insert(0,f'{HERE}/../shortcuts');import count
SIZES={448:(80,20000,200,200,8),963:(160,20000,150,200,8),2010:(320,9000,75,150,4)};N=list(SIZES)# cells: sites, sweeps to settle, sweeps between readings, readings, runs
THINGS=(0,4,6,8,16);FIRST='5 0 1 2 3 0 1 2 4 0 1 3 4 0 2 3 4 1 2 3 4\n'
def sphere(m,rng):x=rng.normal(size=(m,4));c=ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices;return f'{len(c)} '+' '.join(map(str,c.ravel()))+'\n'
def jobs():return sorted(((n,K,r) for n in N for K in THINGS for r in range(SIZES[n][4])),key=lambda j:(-j[0],j[1]==0,j[1]))
def go(j):
    n,K,r=j;m,warm,every,k,_=SIZES[n];seed=26140000+1000*N.index(n)+100*THINGS.index(K)+r;q=subprocess.run([f'{OUT}/many',f'cells={n}',f'sites={m}',f'things={K}',f'warm={warm}',f'every={every}',f'readings={k}',f'seed={seed}',f'most={m+max(8,m//20)}',f'nu={-2+1.35*K}',f'mu={1.9+.13*K}'],input=FIRST if r%2==0 else sphere(m,np.random.default_rng(seed)),capture_output=True,text=True)
    if q.returncode:return (*j,q.stderr[-200:])
    open(f'{OUT}/{n}_{K}_{r}.txt','w').write(subprocess.run([f'{OUT}/reach'],input=q.stdout,capture_output=True,text=True,check=True).stdout);return (*j,'')
AGAIN=[(963,16,2),(448,16,3)]# these two never had exactly the counts asked for. Once more with other seeds and ten times the patience, before any distance was read
def again(j):
    n,K,r=j;m,warm,every,k,_=SIZES[n];seed=26145000+1000*N.index(n)+100*THINGS.index(K)+r;q=subprocess.run([f'{OUT}/many',f'cells={n}',f'sites={m}',f'things={K}',f'warm={warm}',f'every={every}',f'readings={k}',f'seed={seed}',f'most={m+max(8,m//20)}',f'nu={-2+1.35*K}',f'mu={1.9+.13*K}','wait=2e8'],input=FIRST if r%2==0 else sphere(m,np.random.default_rng(seed)),capture_output=True,text=True)
    if q.returncode:return (*j,q.stderr[-200:])
    open(f'{OUT}/{n}_{K}_{r}.txt','w').write(subprocess.run([f'{OUT}/reach'],input=q.stdout,capture_output=True,text=True,check=True).stdout);return (*j,'')
def mean(x):x=np.array(x,float);return float(x.mean()),float(x.std(ddof=1)/len(x)**.5)
def exact():# free spaces of at most 7 sites, each weighed by its number of spanning trees to the power K. The price of a site is set so that small and large ones both turn up
    def trees(s):
        V=max(map(max,s))+1;A=np.zeros((V,V))
        for c in s:
            for a,b in C(c,2):A[a,b]=A[b,a]=1
        return float(round(np.linalg.det((np.diag(A.sum(1))-A)[1:,1:])))
    sh=[(s,n,trees(s)) for s,n in count.shapes(7).items()];worst={}
    for K in(0,1,4,6,8,16):
        def table(nu,mu=.3):
            w=Counter()
            for s,n,t in sh:v=len({x for c in s for x in c});w[v,len(s)]+=np.exp(-mu*len(s)-nu*v+K*np.log(t)-K*8)/n
            return w
        nu=min(np.arange(-3,60,.1),key=lambda x:abs(table(x)[5,5]/sum(table(x).values())-.3));w=table(nu);T=sum(w.values());f=lambda s:Counter({(int(a),int(b)):int(c) for a,b,c in map(str.split,subprocess.run([f'{OUT}/many','exact=12000000',f'things={K}','mu=.3',f'nu={nu}','most=7',f'seed={s}'],capture_output=True,text=True,check=True).stdout.splitlines())})
        with Pool(4) as p:F=list(p.map(f,range(21,25)))
        for k in w:
            v=[a[k]/sum(a.values()) for a in F];e=np.std(v,ddof=1)/2;worst[K]=max(worst.get(K,0),0 if abs(np.mean(v)-w[k]/T)<=5*e else abs(np.mean(v)-w[k]/T))
    return {k:float(v) for k,v in worst.items()}
def score():
    D={};ordi={};rng=np.random.default_rng(26149000)
    for n in N:
        q=np.array([list(map(float,x.split())) for x in subprocess.run([f'{OUT}/reach'],input=''.join(sphere(SIZES[n][0],rng) for _ in range(150)),capture_output=True,text=True,check=True).stdout.splitlines()]);ordi[n]=(*mean(q[:,2]-100/3*np.log(q[:,0]/n)),float(q[:,3].mean()),float((1+q[:,6:18].sum(1).mean())/(1+q[:,6:12].sum(1).mean())))
        for K in THINGS:
            R=[np.array([list(map(float,x.split())) for x in open(f'{OUT}/{n}_{K}_{r}.txt')]) for r in range(SIZES[n][4]) if os.path.exists(f'{OUT}/{n}_{K}_{r}.txt')]
            if len(R)<SIZES[n][4]:D[n,K]=None;continue
            assert all((a[:,0]==n).all() and (a[:,1]==SIZES[n][0]).all() for a in R);x=[a[:,2].mean() for a in R];h=[a[len(a)//2:,2].mean()-a[:len(a)//2,2].mean() for a in R]
            D[n,K]=dict(distance=mean(x),far_less_near=float(np.mean(x[1::2])-np.mean(x[::2])),later_half_less_earlier=mean(h),crowd=mean([a[:,3].mean() for a in R]),from_6_to_12_steps=float(np.mean([(1+a[:,6:18].sum(1).mean())/(1+a[:,6:12].sum(1).mean()) for a in R])))
    E=exact();typ=all(abs(D[n,0]['distance'][0]-v)<=1 for n,v in {448:191.8,963:209.8,2010:223.9}.items())
    def share(K,a,b):
        d=lambda n,k:D[n,k]['distance'];x,t,o=d(b,K)[0]-d(a,K)[0],d(b,0)[0]-d(a,0)[0],ordi[b][0]-ordi[a][0];e=(d(a,K)[1]**2+d(b,K)[1]**2)**.5;f=(d(a,0)[1]**2+d(b,0)[1]**2)**.5;v=(x-t)/(o-t);return float(v),float((e**2+(1-v)**2*f**2)**.5/(o-t))
    out={}
    for K in THINGS[1:]:
        q=[D[n,K] for n in N]
        if None in q:out[K]=dict(answer='not decided: a run failed');continue
        checks={'exact counts':E[K]==0 and E[0]==0,'typical space as before':typ,'the two kinds of start end within 3 points':all(abs(v['far_less_near'])<=3 for v in q),'the later half within 3 points of the earlier':all(abs(v['later_half_less_earlier'][0])<=3 for v in q)};s,l=share(K,N[0],N[-1]),share(K,N[1],N[-1])
        near=all(e<=t and abs(v-1)<=max(.1,2*e) for (v,e),t in((s,.05),(l,.15)));a='keeps up' if near else 'falls behind' if all(v+3*e<1 for v,e in(s,l)) else 'runs ahead' if all(v-3*e>1 for v,e in(s,l)) else 'unclear'
        out[K]=dict(answer=a if all(checks.values()) else 'not decided: a check failed',by_the_rule_without_the_checks=a,checks={k:bool(v) for k,v in checks.items()},share=s,share_of_the_last_doubling=l,leads=[D[n,K]['distance'][0]-D[n,0]['distance'][0] for n in N],power_each_doubling=[(D[b,K]['distance'][0]-D[a,K]['distance'][0])/(100*np.log(b/a)) for a,b in zip(N,N[1:])])
    return dict(answers={K:v['answer'] for K,v in out.items()},each=out,readings={f'{n}, {K}':v for (n,K),v in D.items()},ordinary={n:ordi[n] for n in N},lead_of_ordinary=[ordi[n][0]-D[n,0]['distance'][0] for n in N],power_of_ordinary_space=[(ordi[b][0]-ordi[a][0])/(100*np.log(b/a)) for a,b in zip(N,N[1:])],exact_check_beyond_five_errors=E)
if __name__=='__main__':
    for o,src in(('many',f'{HERE}/many.cpp'),('reach',f'{HERE}/../on_paper/reach.cpp')):
        if not os.path.exists(f'{OUT}/{o}'):subprocess.run(['g++','-O3','-march=native','-ffast-math','-fno-finite-math-only','-std=c++17','-w','-o',f'{OUT}/{o}',src],check=True)
    if MODE=='run':
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,jobs()) if x[3]])
    if MODE=='again':
        with Pool(2) as p:print('still failed:',[x for x in p.map(again,AGAIN) if x[3]])
    if MODE=='score':
        R=score();t=lambda x:float(f'{x:.5g}') if isinstance(x,(float,np.floating)) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x;json.dump(t(R),open(f'{HERE}/many.json','w'),indent=1);print(json.dumps(t(R['answers']),indent=1))
