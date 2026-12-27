"""After the score of HEAR_ALIKE.md: music with one number in it, a pure power of the pitch. How do distances grow with size?    D=3 N=80 SD=1 python one_number.py"""
import sys,os,time;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));ds,n,sd=float(os.environ["D"]),int(os.environ["N"]),int(os.environ["SD"]);sys.argv=["h","n"];import hear_alike as H;np=H.np;from scipy.sparse.csgraph import dijkstra
t=time.time();rng=np.random.default_rng(sd);p=2/ds;lam=np.append(0,(np.arange(1,n)/(n-1))**p);k=lam.mean()**2/lam.var();lam*=k/lam.mean()
O=np.linalg.qr(np.vstack([np.full(n,n**-.5),rng.normal(size=(n-1,n))]).T)[0].T;O*=np.sign(O[0,0])
for w,it in((10,250),(3,250),(1,350),(.3,400),(.1,500),(.03,600)):
    O,e=H.settle(lam,O,w,it)
    if time.time()-t>100:break
L=O.T@(lam[:,None]*O);C=np.maximum(-L,0);np.fill_diagonal(C,0);D=np.exp(-np.array(H.TS)[:,None]*lam);h=D@O**2;s=H.look(C,k);dist=dijkstra(np.where(C>1e-3,1/np.maximum(C,1e-9)**.5,0));print(f'power {ds} places {n} neighbours heard {k:.2f} (d(d+4)/4 = {ds*(ds+4)/4:.2f}) count {np.median(C.sum(1)**2/(C**2).sum(1)):.2f} within three {s[0]:.1f} steps {s[1]:.3f} long way {dist[dist>0].mean():.3f} differ {(h/h.mean(1,keepdims=True)-1).std(1).max():.3f} negative {(np.maximum(L-np.diag(np.diag(L)),0)**2).sum():.0e} {time.time()-t:.0f} s')
