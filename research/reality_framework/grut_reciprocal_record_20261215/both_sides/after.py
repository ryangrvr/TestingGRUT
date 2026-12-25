"""Written while the frozen test was being scored, before its score was seen. It changes no gate and gives no verdict. The price of a cell was added when the runs with a price of sites would not start without it.
python after.py scored_scratch run     the two spaces of the ways test again with the new sampler, from both sides, at that test's own prices. A quarter of an hour on four cores
python after.py scored_scratch read    those runs, and further readings of the scored ones. Writes after.json"""
import sys,os,json,itertools
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
WHAT=sys.argv[2];sys.argv=['x',sys.argv[1],'none']
import both_sides as w
# cells, sites, price of sites, price of a cell to begin from, cells in the past. The pasts are the middle of what the ways test read, and twice that
WAYS={'474, price -8':(474,82,-8,1.41,1625),'712, price off':(712,121,0,1.646,2275),'712, price -5.5':(712,121,-5.5,1.434,2275),'712, price off, past twice as long':(712,121,0,1.646,4550)}
def jobs():return [(f'after_{i}_{r}',dict(cells=n,sites=m,ka=ka,kc=kc,past=p,crowd=(0,w.CROWD)[r%2],sweeps=25000,every=125,seed=27129500+10*i+r)) for i,(n,m,ka,kc,p) in enumerate(WAYS.values()) for r in range(4)]
def check(l):# other code: is it a closed space, and how far across is it? Walls matched in a dictionary, ways found by SciPy
    c=np.array(l.split()[1:],int).reshape(-1,4);u={};E=set();ring={}
    for i,x in enumerate(c):
        x=sorted(map(int,x));assert len(set(x))==4
        for t in itertools.combinations(x,3):u.setdefault(t,[]).append(i)
        E.update(itertools.combinations(x,2))
        for a in x:ring.setdefault(a,[]).append(tuple(b for b in x if b!=a))
    p=np.array(list(u.values()));assert p.shape==(2*len(c),2);round_=all(len({v for t in f for v in t})-len({e for t in f for e in itertools.combinations(t,2)})+len(f)==2 for f in ring.values())
    d=shortest_path(csr_matrix((np.ones(len(p)),p.T),(len(c),)*2),directed=False,unweighted=True);assert np.isfinite(d).all()
    return len(c),len(ring),bool(round_ and len(ring)-len(E)+len(u)-len(c)==0),100*np.log(d.mean()),max(map(len,ring.values()))/len(c)
lines=lambda n:open(f'{w.OUT}/{n}.txt').readlines()
if WHAT=='run':
    with w.Pool(4) as p:print('failed runs:',[x for x in p.map(w.go,jobs()) if x[1]]+[x for x in p.map(w.typical,[((712,121),r,27129560+r) for r in range(4)]) if x[1]])
if WHAT=='read':
    from multiprocessing import Pool as Procs
    P=Procs(4);J=json.load(open(f'{w.HERE}/both_sides.json'));G=J['readings'];R={}
    def lead(names,n,m,first,sides=True):# over typical space with the same counts
        T=[w.far(lines(f'typical_{n}_{r}'))[:,2].mean() for r in range(4)];q=[]
        for a in names:
            v=w.far(lines(a));e=[x.split() for x in open(f'{w.OUT}/{a}.err')];s=np.array([int(x[1]) for x in e if len(x)==2 and x[0].isdigit()]);assert len(s)==len(v) and (v[:,0]==n).all() and (v[:,1]==m).all();q.append(v[s>=first,2].mean()-np.mean(T))
        l,e=w.mean(q);return dict(lead=(l,(e*e+w.mean(T)[1]**2)**.5),far_less_near=float(np.mean(q[1::2])-np.mean(q[::2])) if sides else 'near starts only',each_run=q)
    R['the spaces of the ways test, from both sides']={k:lead([f'after_{i}_{r}' for r in range(4)],n,m,5000) for i,(k,(n,m,*_)) in enumerate(WAYS.items())}
    R['the spaces of the ways test, from both sides']['474, price off']=lead([f'474, all moves_{r}' for r in range(4)],474,82,5000,False)
    old=json.load(open(f'{w.HERE}/../ways/ways.json'))['readings'];R['as the ways test had them']={f'{474 if a=="-8" else 712}, {b}':v['lead'] for a in old for b,v in old[a]['arms'].items()}
    o=R['read again by other code']={}
    for z in w.SIZES:
        n,m=w.SETS[z][:2];k=dict(zip(w.SIZES,(32,24,12,4)))[z];S=[(f'{z}_{r}',len(lines(f'{z}_{r}'))-1-7*i) for r in range(8) for i in range(k//4)];typ=[(f'typical_{n}_{r}',30+80*i) for r in range(4) for i in range(max(1,k//8))];out={}
        rng=np.random.default_rng(27129950+m);balls=[w.sphere(m,rng) for _ in range(max(4,k//4))]
        for a,L in(('ours',[lines(x)[i] for x,i in S]),('typical',[lines(x)[i] for x,i in typ]),('ordinary',balls)):
            c=P.map(check,L,1);f=w.far(L)[:,2];out[a]=dict(spaces=len(L),closed=int(sum(v[2] and (a=='ordinary' or v[0]==n and v[1]==m) for v in c)),largest_difference_in_points=float(np.abs(f-[v[3] for v in c]).max()),share_of_cells_at_the_busiest_site=float(np.mean([v[4] for v in c])))
        o[z]=out
    # how the mean distance itself grows: the power of the number of cells between one size and the next. Ordinary space needs one third
    pw=lambda f:[(f(b)-f(a))/(100*np.log(w.SETS[b][0]/w.SETS[a][0])) for a,b in zip(w.SIZES,w.SIZES[1:])]
    R['power of the distance, each doubling']=dict(ours=pw(lambda z:G[z]['typical']['points']+G[z]['lead'][0]),typical=pw(lambda z:G[z]['typical']['points']),ordinary=pw(lambda z:G[z]['ordinary']['points']))
    t=lambda x:float(f'{x:.5g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
    json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{w.HERE}/after.json','w'),indent=1);print(json.dumps(t(json.loads(json.dumps(R,default=float))),indent=1))
