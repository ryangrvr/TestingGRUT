"""python frames.py   Run after the score. Would turning the directions from site to site remove the mass?
Every site gets its own frame R. A link leaving along direction a feels the shear through (R q^-1 R^T)_aa, averaged over its two ends.
The sum over a site's three directions is tr q^-1 however the frame is turned, so the mean stiffness still rises with the shear."""
from mirror import *
from scipy.spatial.transform import Rotation
def fr(P,R,t):
    N=len(P[0]);i=np.arange(N);d=np.exp(np.append(sh(t)[:2],0));w=np.einsum('vai,i,vai->va',R,d,R);M=np.zeros((N,N))
    for a,p in enumerate(P):
        k=(w[:,a]+w[p,a])/2;np.add.at(M,(i,i),k);np.add.at(M,(p,p),k);np.add.at(M,(i,p),-k);np.add.at(M,(p,i),-k)
    return np.sqrt(np.maximum(np.linalg.eigvalsh(M),0)).mean(),np.trace(M)/N-2*d.sum()
def one(a):
    kind,L,seed=a;r=np.random.default_rng(seed);P=crystal(L) if kind!='rewired and turned' else scramble(L,30*L**3,r).P;N=L**3
    R=np.repeat(np.eye(3)[None],N,0) if kind=='printed' else Rotation.random(N,rng=seed).as_matrix()
    z=fr(P,R,0)[0];c=[(fr(P,R,t)[0]+fr(P,R,-t)[0])/2-z for t in(.25,1)];return dict(kind=kind,side=L,gap=(2*c[0]/.25**2/I)**.5,cost_at_1=c[1],stiffness_error=abs(fr(P,R,1)[1]))
if __name__=='__main__':
    J=[(k,L,27123500+i) for i,(k,L) in enumerate((k,L) for k in('printed','turned','rewired and turned') for L in(6,8,10))]
    with ProcessPoolExecutor(4) as p:o=list(p.map(one,J))
    (here/'frames.json').write_text(json.dumps(o,indent=1,default=float)+'\n')
    for x in o:print({k:v if isinstance(v,(str,int)) else float(f'{v:.4g}') for k,v in x.items()})
