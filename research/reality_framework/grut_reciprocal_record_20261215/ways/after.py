"""Written after the scored run. It changes no gate and gives no verdict.
python after.py scored_scratch run     the rule as it is, with pasts twice as long, on new seeds, eight runs at each size. About an hour on four cores
python after.py scored_scratch read    those runs, and further readings of the scored ones. Writes after.json"""
import sys,os,json,itertools
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
WHAT=sys.argv[2];sys.argv=['x',sys.argv[1],'none']
import ways as w
LONG={'-8':(1000,4000,6000000),'-5.5':(1400,5600,7000000)};RUNS=8;RULE='as the rule has it'
def jobs():return [(f'{z}_long_{r}',dict(cells=w.SIZES[z][0],sites=w.SIZES[z][1],past=LONG[z][1],least=LONG[z][0],ka=w.SIZES[z][2],once=1,kc=1.41,over=(1,2.5)[r%2],warm=LONG[z][2],every=10000,readings=400,seed={'-5.5':27126500,'-8':27126600}[z]+r)) for z in('-5.5','-8') for r in range(RUNS)]
def cells(l):return np.array(l.split()[1:],int).reshape(-1,4)
def again(l):# the distance read again by other code: walls matched in a dictionary, ways found by SciPy
    c=cells(l);u={}
    for i,x in enumerate(c):
        for t in itertools.combinations(sorted(x),3):u.setdefault(t,[]).append(i)
    p=np.array(list(u.values()));assert p.shape==(2*len(c),2);A=csr_matrix((np.ones(len(p)),p.T),(len(c),)*2);return float(shortest_path(A,directed=False,unweighted=True).mean())
def necks(l):# four sites with all four triangles between them, but no cell there. Such a neck cuts space in two. How many there are, and how many cells lie beyond the smaller side of those that cut off at least a twentieth of space
    c=[tuple(sorted(x)) for x in cells(l).tolist()];have=set(c);u={};near={}
    for i,x in enumerate(c):
        for t in itertools.combinations(x,3):u.setdefault(t,[]).append(i)
        for a in x:near.setdefault(a,set()).update(x)
    found=set()
    for a,b,d in u:
        for e in near[a]&near[b]&near[d]:
            t=tuple(sorted((a,b,d,e)))
            if len(set(t))==4 and t not in have and t not in found and all(s in u for s in itertools.combinations(t,3)):found.add(t)
    g=[[] for _ in c]
    for t,(i,j) in u.items():g[i].append((j,t));g[j].append((i,t))
    big=0
    for t in found:
        shut=set(itertools.combinations(t,3));seen={0};q=[0]
        for i in q:
            for j,s in g[i]:
                if j not in seen and s not in shut:seen.add(j);q.append(j)
        assert len(seen)<len(c);big+=min(len(seen),len(c)-len(seen))>=len(c)/20
    return len(found),big
def lines(n):return open(f'{w.OUT}/{n}.txt').readlines()
if WHAT=='run':
    with w.Pool(4) as p:print('failed runs:',[x for x in p.map(w.go,jobs()) if x[1]])
if WHAT=='read':
    J=json.load(open(f'{w.HERE}/ways.json'));G=J['readings'];R={};names=[j[0] for j in w.plan()]
    from multiprocessing import Pool as Procs
    with w.Pool(4) as p:Q=dict(zip(names+[j[0] for j in jobs()],p.map(w.read,names+[j[0] for j in jobs()])))
    P=Procs(4)
    for z,(n,m,_,_,lo,hi,_,_,runs) in w.SIZES.items():
        T=100*np.log(G[z]['typical']['steps']);te=G[z]['typical']['error_in_points'];o=R[z]={}
        # ---- 1. pasts twice as long
        q=[Q[f'{z}_long_{r}'][0] for r in range(RUNS)];a,b=LONG[z][:2];e=np.linspace(a,b,7)
        def lead(s,t):# over independent runs. A run that never had a past of such a length is left out
            v=[x[(x[:,4]>=s)&(x[:,4]<=t),2] for x in q];v=[x.mean()-T for x in v if len(x)];l,d=w.mean(v);return dict(cells_in_the_past=[float(s),float(t)],runs=len(v),lead=(l,(d*d+te*te)**.5))
        x=[v[v[:,4]>=(a+b)/2,2].mean()-T for v in q];l,d=w.mean(x)
        o['pasts twice as long']=dict(lead_from_the_longer_half=(l,(d*d+te*te)**.5),as_scored=G[z]['arms'][RULE]['lead'],each_run=[float(v) for v in x],starts_apart=float(np.mean(x[::2])-np.mean(x[1::2])),by_length=[lead(e[i],e[i+1]) for i in range(6)],price_of_cells=float(np.mean([Q[f'{z}_long_{r}'][2] for r in range(RUNS)])),ends_reached_by_each_run=[Q[f'{z}_long_{r}'][1] for r in range(RUNS)])
        # ---- 2. leads with a part off, less the lead with the rule as it is, in points. The same typical space is in both, so its error drops out
        E={k:w.mean(G[z]['arms'][k]['each_run']) for k in w.ARMS};o['lead with a part off, less the lead of the rule']={k:dict(more=E[k][0]-E[RULE][0],error=(E[k][1]**2+E[RULE][1]**2)**.5,middle_run=float(np.median(G[z]['arms'][k]['each_run'])),middle_run_of_the_rule=float(np.median(G[z]['arms'][RULE]['each_run']))) for k in list(w.ARMS)[1:]}
        # ---- 3. twice the lead of one half, beside that of whole histories
        l,d=G[z]['arms'][RULE]['lead'];L,D=G[z]['lead_of_whole_histories_in_the_last_test'];o['one half and the whole']=dict(half=(l,d),twice_the_half=(2*l,2*d),whole=(L,D),half_over_whole=(l/L,((d/L)**2+(l*D/L**2)**2)**.5))
        # ---- 4. necks. Every tenth space, from pasts of the longer half
        def take(k,rr):
            out=[]
            for r in range(rr):
                x=Q[f'{z}_{k}_{r}'][0];s=lines(f'{z}_{k}_{r}');i=[i for i in range(len(s)) if k=='typical' or x[i,4]>=(lo+hi)/2][::10 if k!='typical' else 2];c=np.array(P.map(necks,[s[j] for j in i],4));out.append(np.c_[x[i,2]-T,c,x[i,3]])
            return out
        t=take('typical',2);t0=np.concatenate(t);N=o['necks']=dict(typical=dict(necks=float(t0[:,1].mean()),that_cut_off_a_twentieth=float(t0[:,2].mean()),spaces=len(t0),busiest_site=float(t0[:,3].mean())),cases={})
        for k in w.ARMS:
            v=take(k,runs[1-w.ARMS[k][1]]);c=[w.mean([x[:,i].mean() for x in v]) for i in(0,1,2,3)];N['cases'][k]=dict(necks=c[1],that_cut_off_a_twentieth=c[2],busiest_site=c[3],spaces=sum(map(len,v)),lead_of_these=c[0])
        # ---- 5. other code
        l=[s for k in list(w.ARMS)+['typical'] for s in lines(f'{z}_{k}_1')[::25][:4]];o['distance read again by other code']=dict(spaces=len(l),largest_difference_in_points=float(np.abs(100*np.log(P.map(again,l,1))-np.concatenate([Q[f'{z}_{k}_1'][0][::25][:4,2] for k in list(w.ARMS)+['typical']])).max()))
    json.dump(R,open(f'{w.HERE}/after.json','w'),indent=1);print(json.dumps(R,indent=1))
