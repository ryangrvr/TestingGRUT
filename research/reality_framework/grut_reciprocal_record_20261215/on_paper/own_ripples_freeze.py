"""Do gravity's own ripples freeze a moving net, with no matter in it? For THE_MOVING_WORLD.md, section 9.
python own_ripples_freeze.py run | score"""
import sys,os,json,time
A=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import moving as m,matter_active as a;np=m.np
N,SWEEPS=12,60;L=N**.25;BOX=np.full(4,L);Q=np.random.default_rng(1).random((2,4))*2*np.pi/L;TW=np.array([.3,.2,.4,.35])
def cost(U,own,kinds):
    if not own and not kinds:return 0.
    try:
        w=m.flat(U*L,BOX);e=0.
        if own:e+=N*a.own(m.sl.Net(U*L,BOX,w['cells']),np.eye(4),Q)[0]
        if kinds:e+=kinds*m.weight(w,TW)
        return e
    except AssertionError:return np.inf
def walk(j):# places wander in a flat box. At the end: how far is each from where it was at half time, the common drift taken off? One: where it was. Nought: anywhere
    own,kinds,s=j;t=time.time();g=np.random.default_rng(s);U=g.random((N,4));e=cost(U,own,kinds)
    while not np.isfinite(e):U=g.random((N,4));e=cost(U,own,kinds)
    d=.2;acc=tot=0;C=[];X=U.copy()# X does not jump at the walls
    for k in range(SWEEPS):
        for _ in range(N):
            i=g.integers(N);y=d*g.normal(size=4);V=U.copy();V[i]=(V[i]+y)%1;f=cost(V,own,kinds);tot+=1
            if g.random()<np.exp(min(0.,e-f)):U,e=V,f;X[i]+=y;acc+=1
        if k<SWEEPS//2 and k%4==3:d=min(.5,d*(1.4 if acc>.4*tot else .7 if acc<.2*tot else 1));acc=tot=0
        if k==SWEEPS//2-1:X0=X.copy()
        if k>=SWEEPS*3//4:D=X-X0;D=D-D.mean(0);C.append(np.cos(2*np.pi*D).mean())
    return dict(own=own,kinds=kinds,seed=s,kept=float(np.mean(C)),taken=acc/max(tot,1),step=float(d),seconds=round(time.time()-t))
JOBS=[(1,1,1),(0,24,1),(1,0,1),(1,0,2),(0,0,1),(0,0,2)]
if __name__=='__main__' and A[1:]==['run']:
    from multiprocessing import Pool
    R=[]
    with Pool(4) as p:
        for x in p.imap_unordered(walk,JOBS,chunksize=1):R.append(x);json.dump(R,open(f'{HERE}/own_ripples_freeze_runs.json','w'),indent=1);print(len(R),'of',len(JOBS),x['seconds'],flush=True)
    print('all done')
if __name__=='__main__' and A[1:]==['score']:
    R=json.load(open(f'{HERE}/own_ripples_freeze_runs.json'));O={};st=lambda v:'liquid' if max(v)<.2 else 'frozen' if min(v)>.5 else 'between'
    for o,k in((0,0),(0,24),(1,0),(1,1)):v=[x['kept'] for x in R if x['own']==o and x['kinds']==k];O[('own ripples' if o else 'no ripples')+f', {k} kinds']=dict(kept=[round(y,3) for y in v],taken=[round(x['taken'],2) for x in R if x['own']==o and x['kinds']==k],state=st(v))
    ok=O['no ripples, 0 kinds']['state']=='liquid' and O['no ripples, 24 kinds']['state']=='frozen';O['verdict']='nothing is said' if not ok else {'liquid':"gravity's own ripples leave space liquid",'frozen':"gravity's own ripples freeze space",'between':'not decided'}[O['own ripples, 0 kinds']['state']];json.dump(O,open(f'{HERE}/own_ripples_freeze.json','w'),indent=1);print(json.dumps(O,indent=1))
