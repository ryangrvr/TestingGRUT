"""Endpoint dynamic stiffness of a frozen harmonic line. Compare Schur elimination with dD/dW."""
import numpy as np
import json,sys
from pathlib import Path
def matrix(l,W,r):
    I=np.eye(l+1);D=np.diff(I,axis=0);P=I[0]-I[-1]
    V=np.outer(P,P);G=l*D.T@D-V
    H=V+W*G-r*np.diag([0]+[1]*(l-1)+[0])
    # Columns extend unit endpoint data through the internal inertial stages.
    X=np.zeros((l+1,2));X[[0,-1]]=np.eye(2)
    X[1:-1]=np.linalg.solve(H[1:-1,1:-1],-H[1:-1][:,[0,-1]])
    return X.T@H@X,X.T@G@X
def run():
    Q=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2)
    z=[]
    for l in (3,5):
        for W in (.125,.25,.5,.875,1.):
            for omega in (0.,1.,2.,3.):
                r=l*omega**2/486
                D,G=matrix(l,W,r)
                h=1.e-4
                def at(a):return matrix(l,W+a*h,r)[0]
                diff=(8*(at(1)-at(-1))-at(2)+at(-2))/(12*h)
                defect=np.max(abs(diff-G))
                assert defect<1.e-9
                lam=np.diag(Q.T@D@Q)
                if l==3:
                    k=3*W
                    assert np.allclose(lam,[-r-r*r/(k-r),2-r/9-r*r/(9*(3*k-r))],rtol=0,atol=5e-14)
                if omega:
                    assert min(np.linalg.eigvalsh(G))>0
                else:
                    assert np.allclose(lam,[0,2]) and np.max(abs(G))<1e-13
                z.append(dict(legs=l,W=W,omega=omega,response=lam.tolist(),
                              slope=np.linalg.eigvalsh(G).tolist(),difference=float(defect)))
    return z
if __name__=='__main__':
    (Path(sys.argv[1])/'line.json').write_text(json.dumps(run(),indent=1)+'\n')
