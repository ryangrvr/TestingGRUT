"""Written after the scored run. It changes no gate and gives no verdict.
python after.py scored_scratch run     four more worlds without the lottery, at -5.5 with 8,000 cells, from new seeds. In one of the two scored worlds the lead was still falling, so these settle twice as long. Half an hour on four cores
python after.py scored_scratch read    those worlds, and further readings of the scored ones. Writes after.json"""
import sys,os,json,itertools
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
WHAT=sys.argv[2];sys.argv=['x',sys.argv[1],'none']
import hold as h
f=h.f;NAME,N='no lottery, -5.5',8000;MORE=(3,4,5,6);pool=h.Pool(4)
if WHAT=='run':
    a=h.ARMS[NAME][0];J=[(f'{NAME}_{N}_{t}',4,dict(a,target=N,warm=40000,sweeps=50000,every=400,src=2,steps=80,seed=27125700+t,shape=1,long=x[0],longka=x[1],thin=x[2])) for t,x in zip(MORE,(h.C,h.S1(8))*2)]
    print('failed runs:',[x for x in pool.map(h.go,J) if x[1]])
if WHAT=='read':
    S=json.load(open(f'{h.HERE}/hold.json'));G=S['readings'];R={}
    # ---- 1. the four longer worlds. Each world's mean lead counts as one reading, and the error is their scatter
    P=[f.measure(h.lines(NAME,N,t)) for t in MORE];n3,n0=h.counts(NAME,np.concatenate(P));start=h.lines(NAME,N,3)[0];ball=f.line(f.ball(n3//6,np.random.default_rng(9)))
    print('failed spaces:',[x for x in pool.map(f.typical,[('after_ours',start,n3,n0,27125801),('after_ordinary',ball,n3,n0,27125802)]) if x[1]])
    T=f.mean([f.far(f.measure(open(f'{h.OUT}/typical_after_{s}.txt').readlines())) for s in('ours','ordinary')]);Q=np.concatenate(P);X=lambda p:np.stack([np.log(p[:,0]/n3),np.log(p[:,1]/n0)],1);c=np.linalg.lstsq(np.c_[np.ones(len(Q)),X(Q)],f.far(Q),rcond=None)[0]
    y=[100*(f.far(p)-X(p)@c[1:]-T[0]) for p in P];m=[float(v.mean()) for v in y];lead,err=float(np.mean(m)),float((np.var(m,ddof=1)/4+(100*T[1])**2)**.5)
    def share(l,e,F,s):return dict(share_left=l/F,error=((e/F)**2+(l*s/F**2)**2)**.5)
    u,v=G['the rule, -5.5, 4000'],G['the rule, -5.5, 8000'];w=np.log(n3/u['cells'])/np.log(v['cells']/u['cells']);F=u['lead'][0]*(1-w)+v['lead'][0]*w;s=((u['lead'][1]*(1-w))**2+(v['lead'][1]*w)**2)**.5
    R['no lottery at -5.5, four longer worlds']=dict(cells=n3,sites=n0,lead=(lead,err),of_each_world=m,fifths=[[float(z.mean()) for z in np.array_split(v,5)] for v in y],the_rules_own_lead=(F,s),**share(lead,err,F,s))
    # ---- 2. the rule's own lead matched in sites as well as cells: a plane through its six settled readings of 320 cells or more
    K=[G[k] for k in('the rule, 2000','the rule, 4000','the rule, 8000','the rule, 16000','the rule, -5.5, 4000','the rule, -5.5, 8000')];A=np.array([[1,np.log(k['cells']/800),np.log(k['sites']/k['cells']/.15)] for k in K]);W=1/np.array([max(k['lead'][1],.6) for k in K]);b,C=np.linalg.lstsq(A*W[:,None],np.array([k['lead'][0] for k in K])*W,rcond=None)[0],np.linalg.inv((A*W[:,None]).T@(A*W[:,None]))
    z={}
    for k,(cells,sites,l,e) in {'-8, 16,000 cells':(G['no lottery, 16000']['cells'],G['no lottery, 16000']['sites'],*G['no lottery, 16000']['lead']),'-5.5, 8,000 cells, as scored':(G['no lottery, -5.5, 8000']['cells'],G['no lottery, -5.5, 8000']['sites'],*G['no lottery, -5.5, 8000']['lead']),'-5.5, 8,000 cells, four longer worlds':(n3,n0,lead,err)}.items():
        x=np.array([1,np.log(cells/800),np.log(sites/cells/.15)]);z[k]=dict(sites_for_each_cell=sites/cells,the_rules_own_lead=(float(x@b),float((x@C@x)**.5)),**share(l,max(e,.4),float(x@b),float((x@C@x)**.5)))
    R["matched in sites as well as cells"]=dict(plane=[float(v) for v in b],misfits=[float(v) for v in np.array([k['lead'][0] for k in K])-A@b],share=z)
    # ---- 3. cells of four sites: how far on the way from typical (0) to ordinary (1), at every size
    R['cells of four sites, by size']={str(n):dict(triangles=g['cells'],lead=g['lead'][0],ordinary_over_typical=g['ordinary_over_typical'],way=g['lead'][0]/g['ordinary_over_typical'],error=abs(g['lead'][1]/g['ordinary_over_typical'])) for n in(1000,2000,8000) for g in [G[f'cells of four, {n}']]}
    R['way from typical to ordinary, cells of five sites']={k:g['lead'][0]/g['ordinary_over_typical'] for k,g in G.items() if 'lead' in g and not k.startswith('cells of four') and g['cells']>300}
    # ---- 4. distances read again by other code: walls matched in a dictionary, ways found by SciPy
    def again(l,d):
        c=np.array(l.split()[1:],int).reshape(-1,d);w={}
        for i,x in enumerate(c):
            for t in itertools.combinations(sorted(x),d-1):w.setdefault(t,[]).append(i)
        p=np.array(list(w.values()));assert p.shape==(d*len(c)//2,2);A=csr_matrix((np.ones(len(p)),p.T),(len(c),)*2);return float(shortest_path(A,directed=False,unweighted=True).mean())
    o={}
    for k,n,d in(('the rule',16000,4),('no lottery',16000,4),(NAME,N,4),('cells of four',8000,3)):
        l=h.lines(k,n,1)[::15]+h.lines(k,n,2)[::15];o[f'{k}, {n}']=dict(spaces=len(l),largest_difference=float(np.abs(np.array([again(x,d) for x in l])-h.measure(k,l)[:,2]).max()))
    R['distance read again by other code']=o
    json.dump(R,open(f'{h.HERE}/after.json','w'),indent=1);print(json.dumps(R,indent=1))
