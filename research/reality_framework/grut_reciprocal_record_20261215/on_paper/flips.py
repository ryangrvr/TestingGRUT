"""All ways to cut six places, and one formula for what the outside can notice. For WHICH_CUT.md, section 4. Both sides of a contact agree on its shape.
python flips.py     exact but for rounding, half a minute"""
import sys,itertools as it,numpy as np,seven_places as s
from scipy.spatial import Delaunay
E15=list(it.combinations(range(6),2))
def on_all(X,cells,eta):# in all fifteen edges, whether a cell uses them or not
    n,K=s.assemble(X,cells,eta,'shape');H=np.zeros((15,15));I=[E15.index(t) for t in n];H[np.ix_(I,I)]=K;return H
def test(X,eta):# the six cells that leave out one place each fall into two ways to fill the same room, by the sign with which each place enters
    a,k=s.factor(X,eta);P=[i for i in range(6) if a[i]>0];M=[i for i in range(6) if a[i]<0];H=on_all(X,[s.SIX[i] for i in P],eta)-on_all(X,[s.SIX[i] for i in M],eta);n=np.array([a[i]*a[j] for i,j in E15]);c=(n@H@n)/(n@n)**2;return tuple(sorted((len(P),len(M)))),c/k,np.abs(H-c*np.outer(n,n)).max()/np.abs(H).max(),k
if __name__=='__main__':
    rng=np.random.default_rng(11)
    for nm,eta in(('time like space',np.ones(4)),('real time',np.array([1,1,1,-1.]))):
        R={}
        for _ in range(1500):
            X=rng.normal(size=(6,4));q=test(X,eta);R.setdefault(q[0],[]).append(q[1:])
        for m,v in sorted(R.items()):v=np.array(v);print(nm,m[0],'cells for',m[1],':',len(v),'cases | found over the formula: middle %.8f, nine of ten %.6f to %.6f'%(np.median(v[:,0]),*np.quantile(v[:,0],[.05,.95])),'| anything beside the one pattern, middle %.0e'%np.median(v[:,1]))
    # near a common sphere: the two ways to cut come together
    for nm,eta in(('time like space',np.ones(4)),('real time, sphere of space and time alike',np.array([1,1,1,-1.]))):
        X=rng.normal(size=(6,4));X/=np.linalg.norm(X,axis=1)[:,None];out=[]
        for e in(1e-1,1e-2,1e-3,1e-4,0):
            Z=X.copy();Z[0]*=1+e;a,k=s.factor(Z,eta);P=[i for i in range(6) if a[i]>0];M=[i for i in range(6) if a[i]<0];A,B=[on_all(Z,[s.SIX[i] for i in p],eta) for p in(P,M)];out.append('%.1e'%(np.abs(A-B).max()/np.abs(A).max()))
        print(nm,'| difference as the six places come to lie on one sphere',out)
