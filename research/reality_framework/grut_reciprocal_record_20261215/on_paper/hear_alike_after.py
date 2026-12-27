"""After the score of HEAR_ALIKE.md. Larger solids, with twice the patience: does it hold as the world grows?    python hear_alike_after.py     about six minutes on four cores; writes hear_alike_after.json"""
import sys;sys.argv=['h','n'];import hear_alike as h,json,time;np=h.np
from multiprocessing import Pool
def go(j):
    n,seed=j;t=time.time();rng=np.random.default_rng(seed);W=[h.sized(h.solid,n,rng) for _ in range(6)];R=[h.M.shuffled(A,rng) for A in W];real,rand=np.mean([h.look(A) for A in W],0),np.mean([h.look(A) for A in R],0);lam=h.typical(W,n);O=np.linalg.qr(np.vstack([np.full(n,n**-.5),rng.normal(size=(n-1,n))]).T)[0].T;O=O*np.sign(O[0,0]);out=[]
    for w,it in((10,500),(3,500),(1,700),(.3,900),(.1,1200),(.03,1500),(.01,1500)):
        O,e=h.settle(lam,O,w,it);L=O.T@(lam[:,None]*O);C=np.maximum(-L,0);np.fill_diagonal(C,0);g=h.look(C);out.append([w,float((np.maximum(L-np.diag(np.diag(L)),0)**2).sum()),*[float((g[i]-rand[i])/(real[i]-rand[i])) for i in(0,1)]])
    D=np.exp(-np.array(h.TS)[:,None]*lam);q=D@O**2;return dict(places=n,seed=seed,score=float(np.mean(out[-1][2:])),along=out,hear_differently=float((q/q.mean(1,keepdims=True)-1).std(1).max()),count=float(np.median(C.sum(1)**2/(C**2).sum(1))),seconds=time.time()-t)
if __name__=='__main__':
    with Pool(4) as p:A=[]
    with Pool(4) as p:
        for r in p.imap_unordered(go,[(240,8241),(180,8181),(180,8182),(110,8111),(110,8112),(70,8071)]):A.append(r);json.dump(A,open(f'{h.HERE}/hear_alike_after.json','w'),indent=1);print(r['places'],'score',round(r['score'],2),'along the way',[(a[0],f'{a[1]:.0e}',round(a[2],2),round(a[3],2)) for a in r['along'][2:]],'differ',round(r['hear_differently'],3),'count',round(r['count'],2),round(r['seconds']),'s',flush=True)
