"""Is it remembered that something is turned all the way round once, and twice? For THE_WHOLE.md, section 4. Every place carries a turn in space, any of the three kinds, and follows its neighbours, but not strictly.
python once_or_twice.py run      the frozen test; writes once_or_twice_runs.json
python once_or_twice.py score    once; writes once_or_twice.json"""
import sys,os,json,time
import numpy as np
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));CAP=1500
def life(j):# a turn is four numbers of length one, and the turn does not care about their common sign. The pull of a neighbour is 2 (q.q')^2, which for small differences is the same as in going_round.py
    shape,T,times,R,seed=j;t0=time.time();rng=np.random.default_rng(seed);d=len(shape);ix=np.indices(shape);black=ix.sum(0)%2==0;L=shape[0];ax=tuple(range(1,d+1));q=np.zeros((R,)+shape+(4,));f=np.pi*times*ix[0]/L;q[...,0]=np.cos(f);q[...,3]=np.sin(f);dot=lambda a,b:(a*b).sum(-1);step=1.2*min(1.,T**.5);S=[];E=[];ts=[]
    for t in range(CAP+1):
        if t<20 or t%10==0:
            c=dot(q,np.roll(q,-1,1));sg=np.prod(np.where(c<0,-1.,1.),axis=1).reshape(R,-1).mean(1);S.append(float((sg<0).mean()));E.append(float((2*(1-c*c)).mean()));ts.append(t)# does the sign come back turned round, along most lines; and how much the neighbours along the way differ
        for half in(black,~black):
            n=q+step*rng.normal(size=q.shape)*rng.random(q.shape[:-1]+(1,));n/=np.linalg.norm(n,axis=-1,keepdims=True);g=0.
            for x in ax:
                for k in(1,-1):b=np.roll(q,k,x);g=g+2*(dot(n,b)**2-dot(q,b)**2)
            q=np.where((half&(np.log(rng.random(g.shape))<g/T))[...,None],n,q)
    return dict(dimensions=d,length=L,restless=T,times=times,rounds=ts,sign_turned=S,strain=E,seconds=time.time()-t0)
JOBS=[((12,)*3,T,k,12,81) for T in(.3,.5,.7) for k in(0,1,2)]+[((24,24),T,k,24,82) for T in(.3,.5) for k in(0,1,2)]+[((24,),T,k,200,83) for T in(.3,.5) for k in(0,1,2)]
if __name__=='__main__' and sys.argv[1]=='run':
    with Pool(4) as p:A=p.map(life,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/once_or_twice_runs.json','w'));print('done',len(A))
if __name__=='__main__' and sys.argv[1]=='score':
    A=json.load(open(f'{HERE}/once_or_twice_runs.json'));late=lambda x:float(np.mean(x[-30:]));T={}
    for d in(3,2,1):
        for w in(.3,.5,.7):
            g={a['times']:a for a in A if a['dimensions']==d and a['restless']==w}
            if g:n=late(g[0]['strain']);T[f'{d} dimensions, restlessness {w}']=dict(once_sign_still_turned=late(g[1]['sign_turned']),strain_left_of_once=late(g[1]['strain'])-n,strain_left_of_twice=late(g[2]['strain'])-n,twice_sign_turned=late(g[2]['sign_turned']),strain_of_twice_at_start=float(np.max(g[2]['strain'][5:20]))-n)
    s=[T[f'3 dimensions, restlessness {w}'] for w in(.3,.5,.7)];once=[a['once_sign_still_turned']>=.9 for a in s];gone=[a['strain_left_of_twice']<.5*a['strain_left_of_once'] and a['twice_sign_turned']<=.2 for a in s]
    V='once is remembered, twice comes undone' if all(once) and all(gone) else 'it is not so' if not any(once) or all(a['strain_left_of_twice']>2*a['strain_left_of_once'] for a in s) else 'not decided';json.dump(dict(verdict=V,table=T),open(f'{HERE}/once_or_twice.json','w'),indent=1);print(V);[print(k,{a:round(b,3) for a,b in v.items()}) for k,v in T.items()]
