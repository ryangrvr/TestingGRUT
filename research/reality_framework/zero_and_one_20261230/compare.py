"""How long does it take to compare two things?   python compare.py"""
import io,contextlib,json
import numpy as np
from scipy.linalg import expm
with contextlib.redirect_stdout(io.StringIO()):from clock import alone,eps
out={};r=np.random.default_rng(0)
# ---- 1. the review's four examples ------------------------------------------------------------------------------------------------------------------
D=[np.diag([3*q+1.,3*q+2,3*q+3]) for q in range(4)];O=np.array([[-1,2,2],[2,-1,2],[2,2,-1]])/3;S=np.array([[1,1,0],[0,1,1],[0,0,1.]])
rot=lambda Y:[Y[0],Y[1],O.T@Y[2]@O,O.T@Y[3]@O];C=[S.T@d@S for d in D];ex={'A':D,'B':rot(D),'C':C,'D':rot(C)}
def mix(a,b):u=[np.linalg.svd(y)[0] for y in(a,b)];return np.sort(np.round(abs(u[0].T@u[1]),9),axis=None)
for k,Y in ex.items():out[k]=int(alone(Y,3))
print('1. common turnings: ',{k:out[k] for k in ex},'; same masses in A,B and in C,D:',all(np.allclose(np.linalg.svd(a)[1],np.linalg.svd(b)[1]) for p,q in(('A','B'),('C','D')) for a,b in zip(ex[p],ex[q])),'; same measured mixing:',all(np.allclose(mix(ex[p][z],ex[p][z+1]),mix(ex[q][z],ex[q][z+1]),atol=1e-6) for p,q in(('A','B'),('C','D')) for z in(0,2)))
v,w=np.kron([1,0],np.eye(3)[0]),np.kron([0,1],np.eye(3)[2]);print('   a pair with opposite spin that none of the four relations of B notices:',[round(abs(v@np.kron(eps,y)@w),12) for y in ex['B']])
sg=np.array([[[1,0],[0,1]],[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex);bas=[z*s for s in sg[1:] for z in(1,1j)]
def frames(N,shared):                                          # one turning s_i for each family; a shared carrier demands the same change of its four directions
    R=[]
    for i in range(N):
        for b in bas:
            L=np.array([[np.trace(sg[c]@(b.conj().T@sg[a]+sg[a]@b)).real/2 for c in range(4)] for a in range(4)]);row=[]
            for j in range(N-1):row.append(((i==j)*1.-(i==j+1)*1.)*L.ravel() if shared else 0*L.ravel())
            R.append(np.concatenate(row))
    return len(R)-np.linalg.matrix_rank(np.array(R),tol=1e-9)
out['frames']=[int(frames(3,False)),int(frames(3,True))];print('   three families without any mixing: turnings %d; if one and the same carrier acts on all three: %d (one space and time)'%tuple(out['frames']))
# ---- 2. time and strength ------------------------------------------------------------------------------------------------------------------------------
print('2. two things tied with strength g. alike: how long until told completely, x g:',[round(float(next(t for t in np.linspace(0,40/g*0+4/g,40001) if np.sin(g*t)**2>1-1e-7)*g),3) for g in(1,.1,.01)],'= pi/2')
for g in(.5,.1,.01):d=1.;q=(g*g+d*d/4)**.5;print('   different by 1, strength %.2f: best that is ever reached %.5f, after %.2f'%(g,g*g/q/q,np.pi/2/q))
def U13(th):
    a,b=np.array([[np.cos(th),np.sin(th),0],[-np.sin(th),np.cos(th),0],[0,0,1]]),np.array([[1,0,0],[0,np.cos(th),np.sin(th)],[0,-np.sin(th),np.cos(th)]]);Q=a@b;w_=np.array([1.,2,3]);t=np.linspace(0,60,6001);return max(abs((Q[:,0]*np.exp(-1j*np.outer(t,w_)))@Q[:,2])**2)
x=[U13(t) for t in(.2,.1,.05,.025)];print('   families compared through a third one, mixing 0.2, 0.1, 0.05, 0.025: best ever',['%.1e'%q for q in x],'falls with the power %.2f'%(np.log(x[2]/x[3])/np.log(2)));out['power']=float(np.log(x[2]/x[3])/np.log(2))
def life(g,n=1500):
    H=np.diag(np.ones(n-1),1);H=H+H.T;H[0,1]=H[1,0]=g;w_,V=np.linalg.eigh(H);t=np.linspace(0,500,2501);p=abs((V[0]**2*np.exp(-1j*np.outer(t,w_))).sum(1))**2;i=np.argmax(p<np.exp(-1));return t[i]
l=[life(g) for g in(.2,.1)];print('   if it leaves for good: time for strength 0.2 and 0.1: %.1f, %.1f -> %.2f times as long for half the strength'%(l[0],l[1],l[1]/l[0]));out['life']=float(l[1]/l[0])
def chain(n,g=1.):
    N=n+60;H=g*(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1));w_,V=np.linalg.eigh(H);t=np.linspace(0,n,2001);p=abs((V[0]*V[n]*np.exp(-1j*np.outer(t,w_))).sum(1))**2;return t[np.argmax(p>.5*p.max())]
c=[chain(n) for n in(20,40,80)];print('   through n others in a row, all alike: arrives after',[round(float(q),1) for q in c],'for n = 20, 40, 80 -> with a steady speed of %.2f x strength'%(40/(c[2]-c[1])));out['speed']=float(40/(c[2]-c[1]))
# ---- 3. distance ------------------------------------------------------------------------------------------------------------------------------------------
print('3. pull of a carrier without mass in n directions falls like d^(2-n), so comparing takes d^(n-2):',{n:n-2 for n in(3,4,5)},'-> grows like the distance only for n = 3')
def cross(N):
    k=np.array([[0 if i==j else 2*(int(i^j).bit_length())-1 for j in range(2*N)] for i in range(2*N)]);H=np.where(k>0,2.**-k,0);B=H[:N,N:];return np.linalg.svd(B,compute_uv=False)[0]
s=[cross(N) for N in(16,32,64,128)];print('   our own branching law of pairs: from one half of N ends to the other: strength x N =',[round(float(a*N),3) for a,N in zip(s,(16,32,64,128))],'-> time goes with the number of ends, not with the distance');out['ends']=[float(a*N) for a,N in zip(s,(16,32,64,128))]
al=1/137.036;hb=1.0546e-34;G=6.674e-11;print('   electric: comparing is %.0f times slower than light, at every distance'%(np.pi/2/al));out['slower']=np.pi/2/al
for m,d in((1e-14,2e-4),(1e-14,1e-4),(1e-15,1e-4)):print('   two things of %.0e kg, %.0e m apart, by gravity alone: %.1f s'%(m,d,np.pi*hb*d/(2*G*m*m)))
out['gravity']=np.pi*hb*2e-4/(2*G*1e-28);json.dump(out,open('compare.json','w'),indent=1)
