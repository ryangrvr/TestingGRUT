"""How long does a restless world remember that something goes round it once? For GOING_ROUND.md. Every place has a phase and follows its neighbours, but not strictly. At the start the phase goes round once along the first direction, which closes on itself.
python going_round.py run      the frozen test, about two minutes; writes going_round_runs.json
python going_round.py score    once; writes going_round.json"""
import sys,os,json,time
import numpy as np
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));CAP=1500
def life(j):
    shape,T,R,seed=j;t0=time.time();rng=np.random.default_rng(seed);d=len(shape);ix=np.indices(shape);black=ix.sum(0)%2==0;a=np.broadcast_to(2*np.pi*ix[0]/shape[0],(R,)+shape).copy();ax=tuple(range(1,d+1));kept=[];t=0
    while t<CAP:
        t+=1
        for half in(black,~black):z=np.exp(1j*a);h=sum(np.roll(z,k,x) for x in ax for k in(1,-1))/T;a=np.where(half,rng.vonmises(np.angle(h),np.abs(h)),a)
        if t<20 or t%5==0:# how often it goes round, on average over all lines along the first direction. Kept: still nearer to once than to not at all
            D=np.roll(a,-1,1)-a;w=((D+np.pi)%(2*np.pi)-np.pi).sum(1).reshape(R,-1).mean(1)/2/np.pi;kept.append(float((w>.5).mean()))
            if len(kept)>2 and np.mean(kept[-3:])<.5:break
    return dict(dimensions=d,length=shape[0],restless=T,rounds=t,still_kept=t>=CAP,seconds=time.time()-t0)
JOBS=[((16,)*3,T,24,71) for T in(1.2,.7)]+[((32,32),.7,32,72),((32,32),1.2,32,72)]+[((n,)*d,T,60,73) for T in(.7,1.2) for d,n in((3,12),(3,8),(2,16),(2,8),(1,64),(1,32),(1,16),(1,8))]
if __name__=='__main__' and sys.argv[1]=='run':
    with Pool(4) as p:A=p.map(life,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/going_round_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and sys.argv[1]=='score':
    A=json.load(open(f'{HERE}/going_round_runs.json'));g=lambda d,T:{a['length']:(a['rounds'],a['still_kept']) for a in A if a['dimensions']==d and a['restless']==T};row=all(max(r for r,_ in g(1,T).values())<=30 for T in(.7,1.2));sheet=g(2,.7)[32][1] and g(2,.7)[16][0]>=4*g(2,.7)[8][0];solid=g(3,.7)[16][1];wild2=g(2,1.2)[32][0]<=100;wild3=g(3,1.2)[16][1]
    V='it lasts where there is room' if row and sheet and solid else 'it does not' if not(g(2,.7)[32][0]>2*g(2,.7)[8][0] or g(3,.7)[16][0]>2*g(3,.7)[8][0]) else 'not decided';W='only a solid keeps it' if wild2 and wild3 else 'no world keeps it' if wild2 and not wild3 else 'a sheet keeps it as well' if g(2,1.2)[32][1] else 'not decided'
    json.dump(dict(quiet=V,wild=W,rounds={f'{d} dimensions, restlessness {T}':{str(n):('over ' if q else '')+str(r) for n,(r,q) in sorted(g(d,T).items())} for T in(.7,1.2) for d in(1,2,3)}),open(f'{HERE}/going_round.json','w'),indent=1);print(open(f'{HERE}/going_round.json').read())
