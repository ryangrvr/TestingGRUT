"""Would our count have noticed a field with four derivatives in the law? The count of how_many.py on one calm world, as it is, and with such a field put in by hand. For THE_EXTRA_FIELD.md.   python four_steps.py"""
import sys;sys.argv=['x','n'];import rings_by_itself as g;np=g.np
def count(n,s,k,rad,extra):
    o=g.r.cells(n,s,g.r.EUC);u=np.random.default_rng(s).normal(size=3);u*=k/np.linalg.norm(u);Q=lambda w:np.append(u,1j*w);R,L=g.shift(o,Q(k)),g.shift(o,-Q(k)).conj();e=R.shape[1];N=12;t=0
    for a in range(N):
        z=rad*np.exp(2j*np.pi*(a+.5)/N);w=k+z;M,D=g.law(o,Q(w));t+=np.sum(np.linalg.inv(np.block([[M,L],[R.conj().T,np.zeros((e,e))]]))[:len(M),:len(M)].T*D)*z/N;q=k*k-w*w
        if extra==1:t+=(-2*w)/q*z/N# an ordinary field: one step there, one back
        if extra==2:t+=2*q*(-2*w)/q**2*z/N# four derivatives
    return complex(np.round(t,4))
for nm,x in(('the law as it is',0),('with one ordinary field',1),('with one field of four derivatives',2)):print(nm,count(12,1202,.4,.15,x))
