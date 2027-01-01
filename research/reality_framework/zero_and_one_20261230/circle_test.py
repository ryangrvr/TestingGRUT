"""The researcher's thought: 1 = 1 x 1 and charges add, so q = q + q, and the one stays exactly the same. Tried where the second line can be calculated: at the third look, 1 (after) = 1 (change) x 1 (before).   python circle_test.py"""
import numpy as np
from islands_table import table
S=table(8);k=np.arange(8);r=np.random.default_rng(0)
mul=np.zeros((8,8,8))
for a in range(8):mul[a^k,a,k]=S[a]                                       # c = a b : c_(a^b) = S[a][b] a_a b_b
so=[]
for i in range(8):
    for j in range(i):m=np.zeros((8,8));m[i,j]=1;m[j,i]=-1;so.append(m)
n=len(so);rows=[]                                                        # triples (gc, gb, ga): ga(c b) = gc(c) b + c gb(b)
M=np.zeros((512,3*n))
for s,g in enumerate(so):
    M[:,s]=np.einsum('xcb,cd->xdb',mul,g).ravel();M[:,n+s]=np.einsum('xcb,bd->xcd',mul,g).ravel();M[:,2*n+s]=-np.einsum('xy,ycb->xcb',g,mul).ravel()
u,w,v=np.linalg.svd(M);T=v[(w>1e-9).sum():];print('ways to carry the rule around:',len(T))
mat=lambda t:[sum(x*g for x,g in zip(t[a*n:(a+1)*n],so)) for a in range(3)]
L=lambda a:mul[:,a,:];Rm=lambda a:mul[:,:,a]
def keep(T,cond):
    A=np.array([np.concatenate([np.ravel(c) for c in cond(mat(t))]) for t in T]).T;_,w,v=np.linalg.svd(A);r_=(w>1e-9).sum();return v[r_:]@T
best=None
for Jc in(L(1),Rm(1)):
    for Jb in(L(1),Rm(1)):
        for Ja in(L(1),Rm(1)):
            K=keep(T,lambda m:[m[0]@Jc-Jc@m[0],m[1]@Jb-Jb@m[1],m[2]@Ja-Ja@m[2]])
            if len(K)==10:best=(K,Jc,Jb,Ja)
K=best[0];print('with one sign for all three: %d'%len(K));one=np.eye(8)[0]
for nm,c in (('the one of "after" stays exactly',(2,)),('the one of "before" stays exactly',(1,)),('the one of "change" stays exactly',(0,)),('all three ones stay, as q = q + q would have it',(0,1,2))):print('   %-48s: %d carriers left'%(nm,len(keep(K,lambda m:[m[a]@one for a in c]))))
print('The second line holds here with three ones that carry DIFFERENT charges: 0 = (+1) + (-1). So charges add, but it is not q = q + q.')
