"""Checks of CHANCES.md. A second or two."""
from math import comb
import numpy as np
rng=np.random.default_rng(6);X=np.array([[0,1],[1,0]]);I=np.eye
def frame(d):q,r=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)));return [np.outer(q[:,i],q[:,i].conj()) for i in range(d)]
def on(op,k,n):# an operator on one of n records
    out=np.eye(1)
    for i in range(n):out=np.kron(out,op if i==k else I(2))
    return out
def write(P,k,n):return np.kron(P,on(X,k,n))+np.kron(I(len(P))-P,I(2**n))# the first write of the question P into record k, which starts blank

# 1. Writes of questions that exclude each other
for d in(2,3,4):
    for _ in range(20):
        p=frame(d);a=rng.normal(size=d)+1j*rng.normal(size=d);a/=np.linalg.norm(a);n=3;Q=[p[0],p[1],p[0]+p[1]];U=[write(q,k,n) for k,q in enumerate(Q)];s=np.kron(a,np.eye(2**n)[0]);end=U[2]@U[1]@U[0]@s
        assert np.allclose(end,U[0]@U[2]@U[1]@s)# the order does not matter
        one=[np.kron(I(d),on(np.diag([0,1]),k,n)) for k in range(n)];no=lambda k:np.eye(d*2**n)-one[k]
        assert np.allclose(one[0]@U[1]@no(0),0) and np.allclose(no(0)@U[1]@one[0],0)# a write elsewhere never turns a blank record into a written one, or back
        assert np.allclose(one[0]@one[1]@end,0) and np.allclose(one[2]@no(0)@no(1)@end,0) and np.allclose(no(2)@one[0]@end,0)# "either" is written exactly when one of the two is, and never both
print('writes commute, a write elsewhere leaves a record alone, and "either of two" is written exactly when one of them is')

# 2. A rule that is not Born's: the fourth power of the amplitude, shared out over the records there are. It depends on the state alone, and what has no amplitude never happens
a=np.array([.6,.6,.529150262212918]);w=a**2;before=w[0]**2/(w[0]**2+(1-w[0])**2);after=w[0]**2/(w**2).sum()
print('fourth-power rule: chance that the first record is written %.3f. After a write into another record, which never touches the first: %.3f. Born: %.3f and %.3f'%(before,after,w[0],w[0]))

# 3. Which rules are the same whatever else is asked, and add up to one? Every smooth rule is a sum of parts t = 0, 1, 2, ... Part 1 is Born's. Part t adds up to nothing over every full set of answers, and so is free, exactly if
#    C(t+d-2, t) + (d-1)(-1)^t = 0      with d the number of states
free=lambda d:[t for t in range(1,60) if comb(t+d-2,t)+(d-1)*(-1)**t==0]
for d in range(2,8):print(d,'states: free parts',free(d) if d>2 else 'every odd one: '+str(free(d)[:6])+' ...')
def part(t,d,x):# the part t around one direction, as a function of the overlap x: a Jacobi polynomial
    from scipy.special import eval_jacobi
    return eval_jacobi(t,d-2,0,2*x-1)
for d in(2,3,4):
    for t in range(1,8):
        worst=0
        for _ in range(200):v=frame(d)[0];worst=max(worst,abs(sum(part(t,d,np.trace(v@q).real) for q in frame(d))))
        assert (worst<1e-9)==(t in free(d)),(d,t,worst)
print('checked on random full sets of answers with 2, 3 and 4 states')
