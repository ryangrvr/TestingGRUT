"""Can what two hold between them change how much light comes out next? The reviewer's control: same parts, same counts, and only the sign of the relation differs.
Two things that can each give off one portion of light into the same field, a distance d apart. Known physics (Dicke 1954, Lehmberg 1970). Exact. python relation.py"""
import numpy as np
from scipy.linalg import expm
s=np.array([[0,1],[0,0]],float);I=np.eye(2);S=[np.kron(s,I),np.kron(I,s)];n=sum(x.T@x for x in S)          # state 0: nothing to give, 1: one portion
F=lambda kd:np.sinc(kd/np.pi)                                                                             # how far both feel the same field: sin(kd)/kd
def flow(f):
    G=np.array([[1,f],[f,1]]);J=np.eye(4);L=np.zeros((16,16))
    for a in(0,1):
        for b in(0,1):A,B=S[a],S[b];L+=G[a,b]*(np.kron(A,B)-.5*np.kron(B.T@A,J)-.5*np.kron(J,(B.T@A).T))
    return L,sum(G[a,b]*S[a].T@S[b] for a in(0,1) for b in(0,1))
def start(y,sign):
    v=np.array([0,1,sign,0.])/2**.5;M=np.diag([0,.5,.5,0.]) if sign==0 else np.outer(v,v);return (1-y)**2*np.diag([1.,0,0,0])+2*y*(1-y)*M+y*y*np.diag([0,0,0,1.])
one=lambda R,k:np.einsum('ijkj->ik' if k==0 else 'jijk->ik',R.reshape(2,2,2,2))
if __name__=='__main__':
    y=.3;R={k:start(y,k) for k in(1,-1,0)}
    print('each part looks the same in all three:',max(abs(one(R[k],q)-one(R[0],q)).max() for k in R for q in(0,1)),'| counts the same:',max(abs(np.diag(R[k])-np.diag(R[0])).max() for k in R))
    for kd in(0.,1.,np.pi,6.):
        f=F(kd);L,Q=flow(f);q={k:np.trace(Q@R[k]) for k in R}
        out={k:[2*y-np.trace(n@(expm(L*t)@R[k].ravel()).reshape(4,4)) for t in(1.,50.)] for k in R}
        print('distance x wave number %.2f: feel the same field %.2f | light per time at the start: plus %.3f minus %.3f no relation %.3f | plus less minus %.4f, and 2 x 2(y-y^2) x F = %.4f | light after 1: %.3f %.3f %.3f, in the end %.3f %.3f %.3f'%(kd,f,q[1],q[-1],q[0],q[1]-q[-1],4*(y-y*y)*f,*[out[k][0] for k in(1,-1,0)],*[out[k][1] for k in(1,-1,0)]))
