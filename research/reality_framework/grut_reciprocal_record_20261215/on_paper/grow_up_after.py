"""After the score of WORLD_FROM_TONES.md: the first solid again, with far more patience from 480 places on. Is the slow drift real?    python grow_up_after.py     up to an hour; writes grow_up_after.json as it goes"""
import sys,json,time;sys.argv=['g','n'];import grow_up as g;np=g.np
rng=np.random.default_rng(9101);t=time.time();lam,real,net=g.bench('solid',60,rng,8);O=np.linalg.qr(np.vstack([np.full(60,60**-.5),rng.normal(size=(59,60))]).T)[0].T;O=O*np.sign(O[0,0]);A=[]
for w,it in((10,300),(3,300),(1,400),(.3,400),(.1,500),(.03,500)):O,e=g.settle(lam,O,w,it)
for n in(120,240,480,960):
    O=g.split(O,rng);lam,real,net=g.bench('solid',n,rng,3 if n<900 else 2);l=lam
    if n<480:P=((1,200),(.3,300),(.1,400),(.03,500))
    else:O=O.astype(np.float32);l=lam.astype(np.float32);P=((1,500),(.3,700),(.1,1200),(.03,1500),(.03,1500),(.03,1500),(.03,1500)) if n==480 else ((1,600),(.3,800),(.1,1200),(.03,1500),(.03,1500),(.03,1500),(.03,1500),(.03,1500),(.03,1500))
    for w,it in P:
        O,e=g.settle(l,O,w,it)
        if n>=480:C,neg=g.contacts(lam,O);A.append(dict(places=n,w=w,left=e,negative=neg,over_real=g.way(C)/real,way=g.way(C),real=real,network=net,seconds=time.time()-t));json.dump(A,open(f'{g.HERE}/grow_up_after.json','w'),indent=1);print(n,w,f'left {e:.2e} negative {neg:.0e} over real {g.way(C)/real:.3f} way {g.way(C):.3f}',round(time.time()-t),'s',flush=True)
print('done')
