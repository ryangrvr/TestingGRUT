"""The ninth change, the step, and the speed limit: the review's points checked.   python repair.py"""
import io,contextlib,json
import numpy as np
from islands_table import table
r=np.random.default_rng(0);out={}
def big(n,ch):
    S=table(n);k=np.arange(n);X={}
    for a in ch:l=np.zeros((n,n));l[a^k,k]=S[a];X[a]=np.block([[np.zeros((n,n)),-l.T],[l,np.zeros((n,n))]])
    return X
def null(R):w_,v=np.linalg.eigh(R.T@R);return v[:,w_<1e-8*max(1,w_[-1])].T
def alone(X,ch,n):
    A=[]
    for _ in range(40):
        m=r.normal(size=(2*n,2*n))
        for k in ch:m=(m-X[k]@m@X[k])/2
        A.append(m.ravel())
    u,s,v=np.linalg.svd(np.array(A),full_matrices=False);return [x.reshape(2*n,2*n) for x in v[s>1e-9*s[0]]]
X=big(16,range(16));A=alone(X,range(8),16);an=[m-m.T for m in A if 1];rk=np.linalg.matrix_rank(np.array([m.ravel() for m in an]),tol=1e-9);u,s,v=np.linalg.svd(np.array([m.ravel() for m in an]),full_matrices=False);i=v[0].reshape(32,32);i/=np.sqrt(-(i@i)[0,0])
print('1. sixteen parts: left alone by the first eight changes %d numbers, among them %d i; is it a true i: %s'%(len(A),rk,np.allclose(i@i,-np.eye(32))))
q=np.array([np.linalg.norm(i@X[8+b]-X[8+b]@i)**2 for b in range(8)]);print('   how much each outer change disturbs this i:',np.round(q,6).tolist(),'-> only the one that we had chosen leaves it alone');out['disturb']=q.tolist()
X3=big(32,range(32));nine=list(range(8))+[8];i3=np.linalg.multi_dot([X3[k] for k in nine]);R=np.array([(i3@X3[c]-X3[c]@i3).ravel() for c in range(32)]).T;N=null(R);print('   thirty-two parts, with the i of the nine: changes that leave it alone: %d, and they are %s'%(len(N),sorted({int(np.argmax(abs(x))) for x in np.eye(32) if np.linalg.norm(N@x)>1-1e-9})));out['at 32']=len(N)
S=table(32);k=np.arange(32)
def L32(c):m=np.zeros((32,32));[np.add.at(m,(a^k,k),c[a]*S[a]) for a in range(32) if c[a]];return m
from scipy.optimize import minimize
def low(extra):                                                  # smallest size that a change with some of the extra one can give
    def f(p):c=np.zeros(32);c[:9]=p;c[extra]=1;return np.linalg.svd(L32(c),compute_uv=False)[-1]
    return min(minimize(f,r.normal(size=9),method='Nelder-Mead',options=dict(maxiter=1500,fatol=1e-10,xatol=1e-8)).fun for _ in range(4))
c24=low(24);c16=low(16);print('   at thirty-two: the one more that shares the i can give nothing: %s (%.0e); the one more that never gives nothing (%.2f) does not share the i: %s -> with both demands it stays at nine'%(c24<1e-3,c24,c16,16 not in [int(np.argmax(abs(x))) for x in np.eye(32) if np.linalg.norm(N@x)>1-1e-9]));out['more at 32']=[float(c24),float(c16)]
# the weaker reading of 'never nothing': a tilted line
S=table(16);k=np.arange(16)
def Lm(c):m=np.zeros((16,16));[np.add.at(m,(a^k,k),c[a]*S[a]) for a in range(16)];return m
lo=9;ns=0
for _ in range(400):c=np.zeros(16);c[:8]=r.normal(size=8);t=r.normal();c[8]=t;c[9]=t*1.;sv=np.linalg.svd(Lm(c),compute_uv=False);lo=min(lo,sv[-1]/abs(t));ns=max(ns,abs(sv[0]-sv[-1]))
print('   a tilted ninth change never gives nothing either (smallest %.2f), but sizes do not fit (%.1f)'%(lo,ns))
# ---- 2. matter that excludes itself: small algebra with signs --------------------------------------------------------------------------------------------------
n=4;D=2**n
def gen(a):
    m=np.zeros((D,D))
    for s_ in range(D):
        if not s_>>a&1:m[s_|1<<a,s_]=(-1)**bin(s_&((1<<a)-1)).count('1')
    return m
g=[gen(a) for a in range(n)];x,dx=g[:2],g[2:]                                                    # chi_1, chi_2 and their changes
q=lambda M_,p,o:sum(M_[a,b]*p[a]@o[b] for a in range(2) for b in range(2));e=np.array([[0,1],[-1,0.]]);sy=np.array([[1.,.3],[.3,-.7]])
print('2. for matter with a minus on exchange: the four with a minus give only the change of something: %s; the four that stay the same say nothing about a state: %s, but do say how two differ: %s'%(np.allclose(q(e,x,dx),.5*(q(e,x,dx)+q(e,dx,x))),np.allclose(q(sy,x,x),0),not np.allclose(q(sy,x,dx)-q(sy,dx,x),0)))
# ---- 3. can steps made of states carry waves of gravity? commuting averages ---------------------------------------------------------------------------------------
sg=np.array([[[1,0],[0,1]],[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex);J=16
def reach(k,J):
    c=[r.normal(size=2)+1j*r.normal(size=2) for _ in range(J)];p=[r.normal(size=4) for _ in range(J)];B=[]
    for ch,pj in zip(c,p):
        for z in range(2):f=np.eye(2)[z];B+=[np.outer(sg@f@ch.conj(),pj+k/2).ravel(),np.outer((sg@ch)@f,pj+k/2).ravel()]
    return np.linalg.matrix_rank(np.array(B),tol=1e-9)
kz=np.array([1.,0,0,1]);print('3. of the 16 numbers of a step, can be moved at will by states of so many kinds:',{J:int(reach(kz,J)) for J in(1,2,4,6,8,16)},'(waves need all)');out['reach']={str(J):int(reach(kz,J)) for J in(1,2,4,8,16)}
# ---- 4. speed limit ----------------------------------------------------------------------------------------------------------------------------------------------------
wd=lambda k:max(np.log((1+28*z)/(1-4*z)) if 4*z<1 else 0,np.log((1+14*z)/(1-2*z))) if (z:=2.**-k)<.2 else 0
print('4. largest pull at k steps x 2^k: %s (never above 64: %s); sum over all partners with weight e^(mu k): %s'%([round(wd(k)*2**k,1) for k in range(3,9)],all(wd(k)*2**k<=64 for k in range(3,40)),{mu:round(sum(2**((k+1)//2)*wd(k)*np.exp(mu*(k+1)) for k in range(3,400)),0) for mu in(.1,.2,.3)}))
json.dump(out,open('repair.json','w'),indent=1)
