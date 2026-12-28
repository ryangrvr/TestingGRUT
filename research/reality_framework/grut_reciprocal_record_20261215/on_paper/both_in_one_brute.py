"""The law of both_in_one.py written out pair by pair, with waves integrated by numbers on the sphere. For BOTH_IN_ONE.md, section 1. A second.    python both_in_one_brute.py"""
import sys;sys.argv=['x','n'];import both_in_one as b;np=b.np;import itertools as it
# the same law written out pair by pair, with wave functions multiplied and integrated by numbers on the sphere and nothing taken from the program's tables
def D(k,x,al,be,ga):# all entries of the kind k of a turn, by Euler angles
    j=k/2;n=k+1;J=np.zeros((n,n),complex)
    for i in range(n-1):m=j-i-1;J[i,i+1]=np.sqrt(j*(j+1)-m*(m+1))
    Jy=(J-J.conj().T)/2j;w,v=np.linalg.eigh(Jy);m=j-np.arange(n);d=np.einsum('ab,pb,cb->pac',v,np.exp(-1j*np.outer(be,w)),v.conj());return np.exp(-1j*np.outer(al,m))[:,:,None]*d*np.exp(-1j*np.outer(ga,m))[:,None,:]
m,q=1,3;top=m+q;na=12;x,wx=np.polynomial.legendre.leggauss(8);al=np.arange(na)*2*np.pi/na;ga=np.arange(2*na)*2*np.pi/na;A,B,G=[z.ravel() for z in np.meshgrid(al,np.arccos(x),ga,indexing='ij')];W=(np.ones(na)[:,None,None]*wx[None,:,None]*np.ones(2*na)[None,None,:]).ravel();W/=W.sum()
O=b.Orb(top);Y=np.array([np.sqrt(k+1)*D(k,None,A,B,G)[:,(k-a)//2,(k-c)//2] for k,a,c in O.L])# orbitals on the grid
print('orbitals orthonormal, miss %.0e'%np.abs((Y.conj()*W)@Y.T-np.eye(len(O.L))).max())
kinds=(0,1,2);lam=1.3;w=b.World(m,q,kinds,lam);N=w.N
ph=[i for i,a in enumerate(O.L) if a[0]<=max(kinds)];M=np.array([(Y.conj()*(W*Y[p]))@Y.T for p in ph])# <a|phi_p|c>
V=np.einsum('pac,pdb->abcd',M,M.conj()).real/1. # sum_p <a|phi_p|c><b|phi_p^*|d>
K=O.k;ok=(K[:,None,None,None]+K[None,:,None,None]==K[None,None,:,None]+K[None,None,None,:]);V=np.where(ok,V,0)
H=np.zeros((w.n,)*2)
for j,s in enumerate(w.S):
    oc=b.bits(s)
    for c,d in it.combinations(oc,2):
        r=s&~(1<<c)&~(1<<d);g=b.between(s,c,d)
        for i,s2 in enumerate(w.S):
            if s2&r==r:
                e,f=b.bits(s2&~r);H[i,j]+=lam/N*g*b.between(s2,e,f)*(V[e,f,c,d]-V[e,f,d,c])
Z=w.H.toarray()-np.diag(w.E);k=(np.trace(H)-np.trace(Z))/w.n;print('states',w.n,'law against pair-by-pair, miss after a common shift %.0e'%np.abs(H-Z-k*np.eye(w.n)).max(),'size of the law',round(np.abs(H-np.diag(np.diag(H))).max(),3))
