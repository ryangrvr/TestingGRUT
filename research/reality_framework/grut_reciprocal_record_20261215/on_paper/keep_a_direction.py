"""How long does a restless world remember a yes, and how long a direction, in one, two and three dimensions? For LASTING_FACT.md. Every place asks its neighbours and follows them, but not strictly: restlessness 1 or 1.2, where the pull of one neighbour is 1.
python keep_a_direction.py run      the frozen test, under two minutes; writes keep_a_direction_runs.json
python keep_a_direction.py score    once; writes keep_a_direction.json"""
import sys,os,json,time
import numpy as np
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));CAP=4000
def life(j):# rounds until the worlds, taken together, have kept less than half of what they knew
    kind,shape,T,R,seed=j;t0=time.time();rng=np.random.default_rng(seed);d=len(shape);black=np.indices(shape).sum(0)%2==0;ax=tuple(range(1,d+1))
    if kind=='yes':s=np.ones((R,)+shape,np.float32)
    else:s=np.zeros((R,)+shape+(3,),np.float32);s[...,2]=1
    c=[];t=0
    while t<CAP:
        t+=1
        for half in(black,~black):# half of the places at a time, exact chances
            h=sum(np.roll(s,k,a) for a in ax for k in(1,-1))/T
            if kind=='yes':n=np.where(rng.random(h.shape,np.float32)<1/(1+np.exp(-2*h)),1,-1).astype(np.float32);s=np.where(half,n,s)
            else:
                H=np.linalg.norm(h,axis=-1)+1e-6;u=rng.random(H.shape,np.float32);z=np.clip(1+np.log(u+(1-u)*np.exp(-2*H))/H,-1,1);e=h/H[...,None];r=rng.normal(size=e.shape).astype(np.float32);r-=(r*e).sum(-1,keepdims=True)*e;r/=np.linalg.norm(r,axis=-1,keepdims=True)+1e-9;s=np.where(half[...,None],z[...,None]*e+np.sqrt(1-z*z)[...,None]*r,s)
        if t%5==0 or t<20:
            m=s.mean(ax);c.append(float(np.sign(m).mean() if kind=='yes' else (m[:,2]/np.linalg.norm(m,axis=1)).mean()))
            if len(c)>3 and np.mean(c[-3:])<.5:break
    return dict(kind=kind,dimensions=d,places=int(np.prod(shape)),restless=T,rounds=t,still_knows=t>=CAP,seconds=time.time()-t0)
SH={1:[(64,),(512,),(4096,)],2:[(8,8),(24,24),(64,64)],3:[(4,4,4),(8,8,8),(16,16,16)]}
JOBS=[('direction',SH[3][2],T,40,31) for T in(1.,1.2)]+[('yes',SH[2][2],T,40,32) for T in(1.,1.2)]+[(k,sh,T,R,33) for T in(1.,1.2) for k,d,i,R in [('direction',3,1,100),('direction',3,0,400),('direction',2,2,40),('direction',2,1,100),('direction',2,0,400),('direction',1,2,100),('direction',1,1,100),('direction',1,0,400),('yes',2,1,100),('yes',2,0,100),('yes',1,2,100),('yes',1,1,100),('yes',1,0,400)] for sh in [SH[d][i]]]
if __name__=='__main__' and sys.argv[1]=='run':
    with Pool(4) as p:A=p.map(life,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/keep_a_direction_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and sys.argv[1]=='score':
    A=json.load(open(f'{HERE}/keep_a_direction_runs.json'));G=lambda k,d,T:[(a['rounds'],a['still_knows']) for a in sorted((a for a in A if (a['kind'],a['dimensions'],a['restless'])==(k,d,T)),key=lambda a:a['places'])];g=lambda k,d,T:G(k,d,T)[2][0]/G(k,d,T)[1][0]
    three=all(g('direction',3,T)>=4 or G('direction',3,T)[2][1] for T in(1.,1.2));not_two=all(g('direction',2,T)<=1.7 for T in(1.,1.2));not_one=all(g(k,1,T)<=1.7 for T in(1.,1.2) for k in('direction','yes'));two=all(G('yes',2,T)[2][1] for T in(1.,1.2))
    V='a yes needs two dimensions, a direction needs three' if three and not_two and not_one and two else 'it does not' if not three or all(g('direction',2,T)>=4 for T in(1.,1.2)) else 'not decided';json.dump(dict(verdict=V,rounds={f'{k}, {d} dimensions, restlessness {T}':[('over ' if q else '')+str(r) for r,q in G(k,d,T)] for k,d in(('direction',1),('direction',2),('direction',3),('yes',1),('yes',2)) for T in(1.,1.2)}),open(f'{HERE}/keep_a_direction.json','w'),indent=1);print(open(f'{HERE}/keep_a_direction.json').read())
