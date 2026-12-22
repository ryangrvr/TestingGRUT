"""Spin tables that keep the ripples right from trip to trip.

Each ramp leaves about half a percent of a path's spins excited. The ripple survives the wait and
meets the next ramp, so long runs need accurate gaps and accurate higher levels. The six- and
twelve-level tables of the previous test follow the first ramps well but not this build-up. Here
the six lowest states at seventeen couplings are kept with equal weight, in twenty-four levels.
"""
import sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'autonomous_conversion'))
import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh
from spin import matrices,table
SPACE={3:(22,144),5:(16,192)}
def low(h,k):
    if h.shape[0]<700:return eigh(h.toarray(),subset_by_index=(0,k-1))
    a,Q=eigsh(h,k=k,sigma=0,which='LM',v0=np.random.default_rng(572).normal(size=h.shape[0]),tol=1e-12)
    o=np.argsort(a);return a[o],Q[:,o]
def basis(s,l,r,states=6):
    K,B=matrices(s,l,*SPACE[l])
    V=np.linalg.svd(np.column_stack([low(K+w*B,states)[1] for w in np.linspace(.125,1,17)]),full_matrices=False)[0][:,:r]
    p=lambda h:(lambda t:.5*(t+t.T))(V.T@(h@V))
    k,b=p(K),p(B);U=np.linalg.eigh(k+.125*b)[1];k,b=U.T@k@U,U.T@b@U
    return (k+k.T)/2,(b+b.T)/2,K,B
def make(job):
    w,s,l,r,steps=job;k,b,K,B=basis(s,l,r);gap=[]
    for y in(.125,1.):
        e=np.linalg.eigvalsh(k+y*b);f=low(K+y*B,3)[0];gap+=[abs((e[j]-e[0])/(f[j]-f[0])-1) for j in(1,2)]
    for q in steps:
        with open(w/f'spin{s}_{r}_{q}_{l}','wb') as f:k.tofile(f);b.tofile(f);table(k,b,q).tofile(f)
    return s,l,r,max(gap)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    J=[(w,s,l,24,(64,) if s<8192 else (64,128)) for s in(8192,4096,2048) for l in(3,5)]
    with ProcessPoolExecutor(4) as p:
        for z in p.map(make,J):print('s %d legs %d levels %d largest relative gap error %.1e'%z)
