"""Written after the score was seen. It changes no gate and gives no verdict.
python after.py scored_scratch run     eight more free worlds of 500 cells at a price of -5.5, exactly as the scored ones but with other seeds. A quarter of an hour on four cores
python after.py scored_scratch read    those runs, and further readings of the scored ones. Writes after.json"""
import sys,os,json,itertools
import numpy as np
from collections import Counter
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
WHAT=sys.argv[2];sys.argv=['x',sys.argv[1],'none']
import repaired as w
CASES=[(b,a) for a in w.PRICES for b in w.WORDINGS]
def jobs():
    ka,kc=w.PRICES['-5.5'];warm,go_,_=w.FREE[500];return [(f'after, free, -5.5, 500_{r}',dict(target=500,ka=ka,kc=kc,chain=(0,2)[r%2],warm=warm,sweeps=go_,every=(warm+go_)//600,quiet=1,src=4,seed=27131000+r)) for r in range(8)]
def rounds(name,warm):e=np.array([list(map(float,x.split())) for x in open(f'{w.OUT}/{name}.err') if x[0] in '0123456789']);return e[e[:,0]>warm,4]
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
if WHAT=='run':
    with w.Pool(4) as p:print('failed runs:',[x for x in p.map(w.go,jobs()) if x[1]])
if WHAT=='read':
    from multiprocessing import Pool as Procs
    P=Procs(4);J=json.load(open(f'{w.HERE}/repaired.json'));half=json.load(open(f'{w.HERE}/../both_sides/both_sides.json'))['readings'];old=json.load(open(f'{w.HERE}/../price_range/prices.json'))['readings']['-5.5'];H=J['held'];V=J['free'];G=[J['lead_of_ordinary_space'][z] for z in w.SIZES];T=[J['typical'][str(w.SETS[z][0])][0] for z in w.SIZES];gain=G[-1]-G[0];R={}
    lead=lambda k,z:H[k]['sets'][z]['lead'];name=lambda b,a:f'{b}, {a}'
    R['the checks that go by price, each price by itself']={a:dict(free_worlds_settle=V[a]['settled'],the_two_sides_meet=all(abs(v['far_less_near'])<=w.MEET for b in w.WORDINGS for v in H[name(b,a)]['sets'].values()),nothing_drifts=all(abs(v['later_half_less_earlier'][0])<=w.DRIFT for b in w.WORDINGS for v in H[name(b,a)]['sets'].values()),one_extended_body=V[a]['one_extended_body'],distances=H[name('repaired',a)]['answer'],against_the_old_wording=w.against_old(H[name('repaired',a)]['share'],H[name('old',a)]['share'])) for a in w.PRICES}
    # the plain share, and what the frozen rule needed
    R['shares']={name(b,a):dict(share=H[name(b,a)]['share'],errors_below_1=(1-H[name(b,a)]['share'][0])/H[name(b,a)]['share'][1],least_favourable=H[name(b,a)]['least_favourable'],each_doubling=H[name(b,a)]['each_doubling']) for b,a in CASES}
    R['repaired less old, in shares']={a:(H[name('repaired',a)]['share'][0]-H[name('old',a)]['share'][0],(H[name('repaired',a)]['share'][1]**2+H[name('old',a)]['share'][1]**2)**.5) for a in w.PRICES}
    # how often the frozen rule would have spoken, with the smallest leads and the strays as they came out, and not as I had planned them
    rng=np.random.default_rng(11);o=R['what the frozen rule could have said, with the smallest lead as it came out']={}
    for a in w.PRICES:
        k=name('repaired',a);e=[lead(k,z)[1] for z in w.SIZES];o[a]={}
        for s in(.3,.4,.5,.6,.7,.8,1.):
            c=Counter()
            for _ in range(20000):c[w.keeps_up([rng.normal(lead(k,w.SIZES[0])[0]+s*(g-G[0]),x) for g,x in zip(G,e)],e,G,False)]+=1/20000
            o[a][f'true share {s}']={v:round(x,3) for v,x in sorted(c.items()) if x>.0005}
    R['how far one held run strays from the next, points']={**{name(b,a):{z:float(np.std(H[name(b,a)]['sets'][z]['each_run_near_and_far_in_turn'],ddof=1)) for z in w.SETS} for b,a in CASES},'planned for':dict(zip(w.SIZES,w.STRAY))}
    R['far less near, points']={name(b,a):{z:H[name(b,a)]['sets'][z]['far_less_near'] for z in w.SETS} for b,a in CASES}
    def late(k):# the last eighth of each run only: about half the time runs were read under the repaired rule
        L=[(H[k]['sets'][z]['path_near'][-1]+H[k]['sets'][z]['path_far'][-1])/2 for z in w.SIZES];return dict(leads=L,share=(L[-1]-L[0])/gain)
    R['the last eighth of the runs alone']={name(b,a):late(name(b,a)) for b,a in CASES}
    pw=lambda D:[float((y-x)/(100*np.log(w.SETS[q][0]/w.SETS[p][0]))) for x,y,p,q in zip(D,D[1:],w.SIZES,w.SIZES[1:])]
    R['power of the distance, each doubling. Ordinary space needs one third']=dict(ordinary=pw([t+g for t,g in zip(T,G)]),typical=pw(T),**{name(b,a):pw([t+lead(name(b,a),z)[0] for t,z in zip(T,w.SIZES)]) for b,a in CASES},**{'one half of a history, old wording, no price':pw([half[z]['typical']['points']+half[z]['lead'][0] for z in w.SIZES])})
    R['whole histories against one half, old wording']=dict(one_half={z:half[z]['lead'] for z in w.SIZES},times={a:{z:(lead(name('old',a),z)[0]/half[z]['lead'][0],lead(name('old',a),z)[0]/half[z]['lead'][0]*((lead(name('old',a),z)[1]/lead(name('old',a),z)[0])**2+(half[z]['lead'][1]/half[z]['lead'][0])**2)**.5) for z in w.SIZES} for a in w.PRICES},share_of_one_half_over_the_same_sizes=(half['2010']['lead'][0]-half['448']['lead'][0])/(half['2010']['ordinary']['points']-half['2010']['typical']['points']-half['448']['ordinary']['points']+half['448']['typical']['points']))
    R['free worlds of 2,000 and 4,000 cells at -5.5']=dict(repaired={n:{k:V['-5.5']['sizes'][n][k] for k in('duration','space','middle','busiest')} for n in('2000','4000')},old={n:{k:old[q]['values'][i] for k,q in(('duration','duration'),('space','space'),('middle','distance'),('busiest','hub'))} for i,n in enumerate(('2000','4000'))})
    R['power between sizes in free worlds. Ordinary: duration 0.25, space 0.75, distance 0.25']={a:V[a]['power_at_each_doubling'] for a in w.PRICES}
    def each(a,n,i):# the mean of one column in each of the four runs, as a logarithm
        out=[]
        for r in range(4):e=np.array([list(map(float,x.split())) for x in open(f'{w.OUT}/free, {a}, {n}_{r}.err') if x[0] in '0123456789']);out.append(np.log(e[e[:,0]>w.FREE[n][0],i].mean()))
        return w.mean(out)
    R['the same from 2,000 to 4,000 cells, with errors from four runs each']={a:{k:(lambda x,y:((y[0]-x[0])/np.log(2),(x[1]**2+y[1]**2)**.5/np.log(2)))(each(a,2000,i),each(a,4000,i)) for k,i in(('duration',4),('space',5),('middle distance',8))} for a in w.PRICES}
    R['the old wording at -5.5, from 2,000 to 4,000 cells']={k:(old[q]['each'][0],old[q]['each_error'][0]) for k,q in(('duration','duration'),('space','space'),('middle distance','distance'))}
    q=[float(rounds(n,j['warm']).mean()) for n,j in jobs()];s=[rounds(f'free, -5.5, 500_{r}',w.FREE[500][0]).mean() for r in range(2)]
    R['eight more free worlds of 500 cells at -5.5']=dict(short_starts=q[::2],long_starts=q[1::2],starts_end_apart=float(abs(np.log(np.mean(q[1::2])/np.mean(q[::2])))),strays_percent=float(100*np.std(np.log(q),ddof=1)),planned_percent=100*w.WANDER[500],the_two_scored=[float(x) for x in s])
    o=R['read again by other code']={};lines=lambda n:open(f'{w.OUT}/{n}.txt').readlines()
    for z in w.SIZES:
        n,m=w.SETS[z][:2];k={'448':8,'963':6,'2010':4}[z];o[z]={}
        for b,a in CASES:
            L=[];
            for r in range(w.SETS[z][-1]):l=lines(f'{b}, {a}, {z}_{r}');L+=[l[len(l)-1-11*i] for i in range(k)]
            c=P.map(check,L,1);f=w.far(L)[:,2];o[z][name(b,a)]=dict(spaces=len(L),closed=sum(v[2] and v[0]==n and v[1]==m for v in c),largest_difference_in_points=float(np.abs(f-[v[3] for v in c]).max()),share_of_cells_at_the_busiest_site=float(np.mean([v[4] for v in c])))
    t=lambda x:float(f'{x:.5g}') if isinstance(x,float) else {str(k):t(v) for k,v in x.items()} if isinstance(x,dict) else [t(v) for v in x] if isinstance(x,(list,tuple)) else x
    json.dump(t(json.loads(json.dumps(R,default=float))),open(f'{w.HERE}/after.json','w'),indent=1);print(json.dumps(t(json.loads(json.dumps(R,default=float))),indent=1))
