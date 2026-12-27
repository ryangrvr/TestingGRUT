"""The second frozen test of WORLD_FROM_TONES.md, section 7: fresh worlds, and patience until they have settled. All else as in grow_up.py.
python grow_up_again.py run      about an hour on four cores; writes grow_up_again_runs.json as it goes
python grow_up_again.py score    once; writes grow_up_again.json"""
import sys,json,time;WHAT=sys.argv[1];sys.argv=['g','n'];import grow_up as g;np=g.np
def patient(lam,O,n):# as long as distances still grow by more than one in a hundred for 1,500 steps, and at most eight times
    l=lam.astype(O.dtype);last=0
    for w,it in ((1,600),(.3,800),(.1,1200)) if n>=240 else ((1,300),(.3,400),(.1,600)):O,e=g.settle(l,O,w,it)
    for k in range(8):
        O,e=g.settle(l,O,.03,1500 if n>=240 else 500);d=g.way(g.contacts(lam,O)[0])
        if d<1.01*last:break
        last=d
    return O,k+1
def world(kind,seed,top,say):
    rng=np.random.default_rng(seed);t=time.time();n=60;lam,real,net=g.bench(kind,n,rng,8);O=np.linalg.qr(np.vstack([np.full(n,n**-.5),rng.normal(size=(n-1,n))]).T)[0].T;O=O*np.sign(O[0,0])
    for w,it in((10,300),(3,300)):O,e=g.settle(lam,O,w,it)
    while 1:
        O,k=patient(lam,O,n);C,neg=g.contacts(lam,O);D=np.exp(-np.array(g.TS)[:,None]*lam);h=D@O.astype(float)**2;say(dict(kind=kind,seed=seed,places=n,way=g.way(C),real=real,network=net,negative=neg,hear_differently=float((h/h.mean(1,keepdims=True)-1).std(1).max()),count=float(np.median(C.sum(1)**2/(C**2).sum(1))),rounds=k,seconds=time.time()-t))
        if n>=top:return
        O=g.split(O,rng);n*=2;lam,real,net=g.bench(kind,n,rng,3 if n<900 else 2);O=O.astype(np.float32) if n>=480 else O
if __name__=='__main__':
    if WHAT=='run':
        A=[]
        def say(r):A.append(r);json.dump(A,open(f'{g.HERE}/grow_up_again_runs.json','w'),indent=1);print({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()},'over real',round(r['way']/r['real'],3),flush=True)
        for j in(('sheet',9401,480),('sheet',9402,480),('solid',9301,960)):world(*j,say)
        print('done',flush=True)
    if WHAT=='score':op=open;g.open=lambda f,*m:op(f.replace('grow_up_runs.json','grow_up_again_runs.json').replace('grow_up.json','grow_up_again.json'),*m);g.score()
