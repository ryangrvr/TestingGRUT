"""Zero, opposite signs and infinity: the review's cycle and closed worlds, and what they have to do with our sign.   python cycle.py"""
import itertools,json
from fractions import Fraction as F
import numpy as np
from signed_tables import A8 as M
out={}
R=np.array([[1,-1],[1,1]])/2**.5;v=np.array([1.,0]);s=[]
for _ in range(9):s.append('oo' if abs(v[0])<1e-12 else str(round(v[1]/v[0])));v=R@v
print('the cycle:',' -> '.join(s),'; after four steps the amplitude is turned over:',np.allclose(np.linalg.matrix_power(R,4),-np.eye(2)));print('two steps are the sign: J*J = -1 for R*R:',np.allclose(R@R@R@R,-np.eye(2)))
# which common turns of all states does the rule after = change x before allow?
L=np.einsum('ijk->ikj',M);J=L[1];basis=np.array([l.ravel() for l in L])
def allowed(t):
    T=np.cos(t)*np.eye(8)+np.sin(t)*J;r=0
    for a in range(8):m=(T@L[a]@T.T).ravel();r=max(r,np.linalg.norm(m-basis.T@(basis@m)/8))
    return r<1e-9
ok=[k for k in range(16) if allowed(k*np.pi/8)];print('common turns of all states that the rule allows, in sixteenths of a full turn:',ok,'-> two steps of the cycle (a quarter turn) yes, one step (an eighth) no');out['allowed']=ok
# ---- closed worlds of N places, as many plus as minus --------------------------------------------------------------------
for N in(4,8,12):
    X=[x for x in itertools.product((0,1),repeat=N) if sum(x)==N//2];ix={x:i for i,x in enumerate(X)};A=np.ones(len(X))/len(X)**.5;B=A*np.array([(-1)**sum(x[2*p]*x[2*p+1] for p in range(N//2)) for x in X])
    def corr(S,i,j):
        c=0
        for x,k in ix.items():
            if x[j]==0 and x[i]==1:y=list(x);y[j],y[i]=1,0;c+=S[k]*S[ix[tuple(y)]]
        return c
    def test(S,i,j):p=sum(S[k]**2 for x,k in ix.items() if x[i]!=x[j]);return (p+2*corr(S,i,j))/2/p
    c=N/(4*(N-1));print('N=%2d: same chance for every reading of signs: %s; pairs far apart %.4f (%.4f) and %.4f (%.4f); test %.3f and %.3f (%.3f)'%(N,np.allclose(A**2,B**2),corr(A,0,2),c,corr(B,0,2),-c/(N-3),test(A,0,2),test(B,0,2),(N-4)/(2*(N-3))))
# ---- could right-turning neutrinos pair up in empty space? ------------------------------------------------------------------
y=.05/174e9;print('tie of the neutrino to the Higgs: %.1e; pull between two of them from it, against what pairing in empty space needs: about 10^%d'%(y,round(np.log10(y**4/(16*np.pi**2*4*np.pi**2)))));out['tie']=y
# ---- the excess of matter, if the thirteenth quantity is zero as a whole -------------------------------------------------------
k=F(28,79);p=.875;R_=1/k;print('for each proton or neutron: net right-turning neutrinos %.2f, electrons %.3f, net other neutrinos %.2f; quarks/3 - electrons and neutrinos = %.0e'%(R_,p,1-R_-p,1-(R_+p+(1-float(R_)-p))));json.dump(out,open('cycle.json','w'),indent=1)
