"""After the score of WHAT_AN_END_WEIGHS.md: what if space is not quiet? Every cell is turned a little against its neighbours, at random.    python loose_end_after.py     a minute; writes loose_end_after.json"""
import sys;sys.argv=['loose_end.py','n'];import loose_end as l,numpy as np,json
from scipy.linalg import expm
from scipy.sparse.linalg import splu
from multiprocessing import Pool
PL=[(a,b) for a in range(4) for b in range(a+1,4)];SG=np.array([l.GA[a]@l.GA[b]/2 for a,b in PL])
def turned(o,w):# the same rules, but what goes through a wall is turned on the way
    G=np.einsum('ca,aij->cij',o.A,l.GA);one=o.a[:,None,None]*np.eye(4);U=np.array([expm(np.einsum('p,pij->ij',x,SG)) for x in w]);return l.put(o,-(one-G)/2@U,-U.conj().transpose(0,2,1)@(one+G)/2,o.S/2)
def go(m):
    n,seed=m;L=n**.25;o=l.World(np.random.default_rng(seed).random((n,4))*L,L,2.6);w=np.random.default_rng(seed+77).normal(size=(len(o.A),6));V=np.kron(o.vol[:,None],np.eye(4)).astype(complex);R=[]
    for t in(.05,.1,.2,.4,.8):R.append((t,float(np.linalg.eigvals(np.linalg.inv(V.T@splu(turned(o,t*w)).solve(V)/o.vol.sum())).real.mean())))
    return dict(places=n,seed=seed,weight=R)
if __name__=='__main__':
    with Pool(4) as p:A=p.map(go,[(16+i//2,901+i) for i in range(8)],chunksize=1)
    json.dump(A,open(f'{l.HERE}/loose_end_after.json','w'),indent=1);W=np.array([[x[1] for x in r['weight']] for r in A]);T=[x[0] for x in A[0]['weight']]
    for i,t in enumerate(T):print('turned by',t,'rad for each of six directions | weighs, middle',round(float(np.median(W[:,i])),5),'from',round(float(W[:,i].min()),5),'to',round(float(W[:,i].max()),5),'| over the square of the turn',round(float(np.median(W[:,i])/t**2),3))
