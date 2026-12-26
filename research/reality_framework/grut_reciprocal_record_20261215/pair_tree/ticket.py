"""The gates of TEST_SPEC.md, applied to the runs of ../records/many.py and to a baseline of 1 and 2 things.
python ticket.py many_scratch baseline     the baseline runs, ten minutes on four cores
python ticket.py many_scratch score        writes ticket.json, once"""
import sys,os,json,subprocess
import numpy as np
from collections import defaultdict,deque
from itertools import combinations as C
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT,MODE=os.path.abspath(sys.argv[1]),sys.argv[2];sys.argv=['many.py',OUT,'none'];sys.path[:0]=[f'{HERE}/../records',f'{HERE}/../shortcuts'];import many as w,count
N=[448,963,2010];BASE={448:(80,6000,100,100,8),963:(160,5000,60,100,8),2010:(320,3000,40,75,4)};OLD=json.load(open(f'{HERE}/../records/passed.json'));GATE=dict(share=.8,share_error=.05,settle=2.,crowd=30.,not_beyond=1.2,kill=.5)
def go(j):
    n,K,r=j;m,warm,every,k,_=BASE[n];seed=26160000+1000*N.index(n)+100*K+r;q=subprocess.run([f'{OUT}/many',f'cells={n}',f'sites={m}',f'things={K}',f'warm={warm}',f'every={every}',f'readings={k}',f'seed={seed}',f'most={m+max(8,m//20)}',f'nu={-2+1.35*K}',f'mu={1.9+.13*K}'],input=w.FIRST if r%2==0 else w.sphere(m,np.random.default_rng(seed)),capture_output=True,text=True)
    if q.returncode:return (*j,q.stderr[-200:])
    open(f'{OUT}/base_{n}_{K}_{r}.txt','w').write(subprocess.run([f'{OUT}/reach'],input=q.stdout,capture_output=True,text=True,check=True).stdout);return (*j,'')
def tree(s):
    V=max(map(max,s))+1;A=np.zeros((V,V))
    for c in s:
        for a,b in C(c,2):A[a,b]=A[b,a]=1
    L=np.diag(A.sum(1))-A;return np.linalg.det(L[1:,1:]),V,L,A
def distance(s):
    u=defaultdict(list);[u[frozenset(x)].append(i) for i,c in enumerate(s) for x in C(c,3)];nb=[[] for _ in s]
    for a,b in u.values():nb[a].append(b);nb[b].append(a)
    t=0
    for a in range(len(s)):
        d={a:0};q=deque([a])
        while q:
            x=q.popleft()
            for y in nb[x]:
                if y not in d:d[y]=d[x]+1;q.append(y)
        t+=sum(d.values())
    return t/len(s)**2
def small():# on every space of at most 7 sites: does the rule for how a move changes the number of trees agree with counting them outright? And the wrong-parts control
    worst=0;G=defaultdict(list)
    for s in count.shapes(7):
        t,V,L,A=tree(s);P=np.linalg.pinv(L);G[V,len(s)].append((distance(s),round(t),round(t)*(V-1)))
        for a,b in C(range(V),2):
            r=P[a,a]+P[b,b]-2*P[a,b];M=L.copy();e=-1 if A[a,b] else 1;M[a,a]+=e;M[b,b]+=e;M[a,b]-=e;M[b,a]-=e;worst=max(worst,abs(np.linalg.det(M[1:,1:])/t-(1+e*r)))
    parts={f'{k[0]} sites, {k[1]} cells':v for k,v in G.items() if len(v)>1};return worst,parts,min(abs(a[2]/b[2]-1) for v in parts.values() for a,b in C(v,2))
def score():
    R=json.load(open(f'{HERE}/../records/many.json'));d=lambda n,K:R['readings'][f'{n}, {K}'];o=R['ordinary'];s,e=R['each']['16'].get('share',(float('nan'),)*2)
    far=[d(n,16)['far_less_near'] for n in N];crowd=d(2010,16)['crowd'][0];worst,parts,differ=small();B={}
    for K in(1,2):
        for n in N:
            x=[np.array([float(l.split()[2]) for l in open(f'{OUT}/base_{n}_{K}_{r}.txt')]).mean() for r in range(BASE[n][4])];a,b=w.mean(x),OLD['readings'][f'{n}, {K}']['distance'];B[f'{n}, {K}']=dict(now=a,before=b,agrees=bool(abs(a[0]-b[0])<=3*(a[1]**2+b[1]**2)**.5 or abs(a[0]-b[0])<=.5))
    g={'settling: the two starts end within 2 points at every size':all(abs(x)<=GATE['settle'] for x in far),'pace: share at least 0.8 with an error of at most 0.05':s>=GATE['share'] and e<=GATE['share_error'],'crowd: an average cell sees at most 30 cells at a site, at 2,010 cells':crowd<=GATE['crowd'],'added here: not beyond ordinary, share at most 1.2':s<=GATE['not_beyond']}
    c={'baseline: 1 and 2 things come out as before':all(v['agrees'] for v in B.values()),'exact: the rule for the number of trees agrees with counting, to 1e-10':worst<1e-10,'wrong parts: with equal counts the numbers of trees differ by 1% or more, so the shape matters':differ>=.01}
    kill={'share below 0.5 by three errors':s+3*e<GATE['kill'],'the weight does not depend on shape':differ<.01}
    return dict(gates={k:bool(v) for k,v in g.items()},controls=c,kill={k:bool(v) for k,v in kill.items()},verdict='a control failed' if not all(c.values()) else 'killed' if any(kill.values()) else 'pass' if all(g.values()) else 'not decided' if not g['settling: the two starts end within 2 points at every size'] else 'fail',share_for_16_things=(s,e),far_less_near=far,crowd_at_2010=crowd,crowd_in_ordinary_space=o['2010'][2],baseline=B,largest_miss_of_the_tree_rule=worst,equal_counts_different_shape=parts)
if __name__=='__main__':
    if MODE=='baseline':
        with Pool(4) as p:print('failed runs:',[x for x in p.map(go,[(n,K,r) for n in reversed(N) for K in(1,2) for r in range(BASE[n][4])]) if x[3]])
    if MODE=='score':
        R=score();t=lambda x:float(f'{x:.5g}') if isinstance(x,(float,np.floating)) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else bool(x) if isinstance(x,np.bool_) else x;json.dump(t(R),open(f'{HERE}/ticket.json','w'),indent=1);print(json.dumps(t({k:R[k] for k in('gates','controls','kill','verdict','share_for_16_things')}),indent=1))
