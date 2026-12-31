"""What was still missing from the five notes.   python handoff.py"""
import io,contextlib,itertools,json
import numpy as np
from scipy.linalg import expm
r=np.random.default_rng(2);out={};I2=np.eye(2);e2=np.array([[0,1],[-1,0.]]);O2=0*I2;h=np.diag([1,1,-1,-1.]);J=np.block([[e2,O2],[O2,e2]]);Om=h@J;cr=lambda *s:r.normal(size=s)+1j*r.normal(size=s);P=lambda U:np.vstack([I2,U]);sU=lambda n:(lambda q:1j*np.exp(1j*n)*q/np.sqrt(np.linalg.det(q)+0j))(np.linalg.qr(cr(2,2))[0])
B=[z*np.eye(16)[q].reshape(4,4) for q in range(16) for z in(1,1j)];R=np.array([np.concatenate([x for w in(g.conj().T@h+h@g,g@J-J@g.conj()) for x in(w.ravel().real,w.ravel().imag)]) for g in B]).T;u,s,v=np.linalg.svd(R);al=[sum(x*b for x,b in zip(q,B)) for q in v[(s>1e-9).sum():]]
# 1. the projector on what is at a place
frame=lambda U:P(U)/np.sqrt(np.linalg.det(P(U).T@Om@P(U)/1)**.5+0j) if 0 else P(U)/np.sqrt((P(U).T@Om@P(U))[0,1]+0j)
Pi=lambda F:F@np.linalg.inv(e2)@F.T@Om;U=sU(.4);F=frame(U);p=Pi(F);g=expm(.5*sum(r.normal()*x for x in al));V=(lambda Q:Q[2:]@np.linalg.inv(Q[:2]))(g@P(U));other=np.linalg.svd(np.eye(4)-p)[0][:,:2]
print('1. what is at a place: a true projector %s of rank %d, the same for all observers %s; what it leaves out is the other pair, also balanced %s, and its mirror under the tenth change %s'%(np.allclose(p@p,p),round(np.trace(p).real),np.allclose(Pi(frame(V)),g@p@np.linalg.inv(g)),np.allclose(other.conj().T@h@other,0),np.linalg.matrix_rank(np.hstack([other,J@F.conj()]),tol=1e-8)==2))
bal=lambda vs:(lambda M:np.linalg.norm(M@h@M))(F@F.conj().T+sum(np.outer(x,x.conj()) for x in vs));print('   all facts together stay balanced: for what is made of the two %.0e, for anything else %.2f'%(bal([F@cr(2) for _ in range(3)]),bal([cr(4)])))
# 2. the alternative: everything that fits nowhere counts as well (four numbers, with mirror).  Which masses are then possible that no carrier forbids?
with contextlib.redirect_stdout(io.StringIO()):import second as sc
i32=np.linalg.multi_dot([sc.X[k] for k in sc.nine]);w,vv=np.linalg.eigh(sum((lambda K:K.T@K)(np.kron(np.eye(32),m)-np.kron(m.T,np.eye(32))) for m in sc.N));Cm=[x.reshape(32,32).T for x in vv[:,w<1e-8*w[-1]].T]
pau=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])];gs=[-.5j*q for q in pau]+[.5*q for q in pau]
def links(space):
    n=len(space[0]);Gs=[np.kron(np.eye(32),q.real)+np.kron(i32,q.imag) for q in space];Bs=[np.kron(c,np.eye(n*n)[k].reshape(n,n)) for c in Cm for k in range(n*n)];A=np.zeros((len(Bs),)*2)
    for q in Gs:Q=np.array([(q.T@b+b@q).ravel() for b in Bs]);A+=Q@Q.T
    w,v=np.linalg.eigh(A);S=[sum(x*b for x,b in zip(k,Bs)) for k in v[:,w<1e-8*w[-1]].T];bl=sc.op(sc.c.b);keepB=sum(1 for _ in range(1));Q=np.array([(np.kron(bl,np.eye(n)).T@b+b@np.kron(bl,np.eye(n))).ravel() for b in S]).T;return len(S),len(S)-np.linalg.matrix_rank(Q,tol=1e-7)
a=links(gs);b=links([np.block([[q,O2],[O2,-q.conj().T]]) for q in gs]);print('2. masses that no carrier forbids: with one kind of turning %d (and %d if quarks minus electrons is kept); with the mirror image as well %d (%d)'%(*a,*b));out['links']=[*a,*b]
# 3. three different things: hitting, straight distance, chance
n0=.3;x0=(lambda q:q/np.linalg.norm(q))(cr(2));V=sU(n0);Z=np.concatenate([x0,V@x0])/2**.5;row=[]
for ch in(0,np.pi/6,np.pi/2,np.pi):
    m=r.normal(size=3);m/=np.linalg.norm(m);U=V@expm(1j*ch*sum(a_*q for a_,q in zip(m,pau)));mi=np.linalg.norm(Z[2:]-U@Z[:2])/np.linalg.norm(Z[:2]);pr=np.linalg.norm(Z[:2]+U.conj().T@Z[2:])**2;row.append((round(np.degrees(ch)),round(float(mi),4),round(2*np.sin(ch/2),4),round(float(pr),4),round(1+np.cos(ch),4)))
print('3. angle in space, missed by, 2 sin(angle/2), chance density, 1+cos(angle):',row);out['three']=row
# 4. the comparison of four facts, from tables of chances alone
d=np.zeros((4,)*4)
for q in itertools.permutations(range(4)):d[q]=np.linalg.det(np.eye(4)[list(q)])
d=d.ravel();bb=np.einsum('ij,kl->ijkl',Om,Om).ravel();rho=[]
for _ in range(9):Q=np.linalg.qr(P(sU(r.uniform(-1,1))))[0];t=r.uniform(.3,.7);W=np.linalg.qr(cr(2,2))[0];rho.append(Q@W@np.diag([t,1-t])@W.conj().T@Q.conj().T)          # only this table is handed over
def odds(x,y,inter=True):
    M=lambda w_:np.einsum('ijkl,im,jn,ko,lp,mnop->',w_.reshape((4,)*4),x,x,y,y,w_.conj().reshape((4,)*4),optimize=True).real;q=M(bb);return ((M(d+bb)/80,M(d-bb)/80) if inter else ((M(d)+M(bb))/80,)*2)+(q,)
Zm=np.eye(9)
for a_ in range(9):
    for b_ in range(9):
        if a_!=b_:p1,p2,q=odds(rho[a_],rho[b_]);Zm[a_,b_]=1+40*(p1-p2)/q
w=np.linalg.eigvalsh(Zm);hid=[(5,6),(5,7),(6,8),(7,8)];A=range(5);Bi=np.linalg.inv(Zm[np.ix_(A,A)]);er=max(abs(Zm[p_,A]@Bi@Zm[A,q_]-Zm[p_,q_]) for p_,q_ in hid);o=odds(rho[0],rho[1],False);print('4. nine places, handed over as tables of chances only: directions plus %d, minus %d, rest %d; four hidden pairs foretold to %.0e; without interference the two chances are equal: %s'%((w>1e-7*max(abs(w))).sum(),(w<-1e-7*max(abs(w))).sum(),(abs(w)<=1e-7*max(abs(w))).sum(),er,np.isclose(o[0],o[1])));out['rank']=[int((w>1e-7*max(abs(w))).sum()),int((w<-1e-7*max(abs(w))).sum())]
# 5. at rest: three cases
N=4096;Lx=400;x=(np.arange(N)-N/2)*Lx/N;k=2*np.pi*np.fft.fftfreq(N,Lx/N);w0=5.;s0=np.exp(-x*x/4/w0**2);s0/=np.sqrt((s0**2).sum())
def run(m,t):
    a,b=np.fft.fft(s0/2**.5),np.fft.fft(s0/2**.5);E=np.sqrt(k*k+m*m)+1e-15;c,s_=np.cos(E*t),np.sin(E*t)/E;A=(c-1j*k*s_)*a-1j*m*s_*b;B_=(c+1j*k*s_)*b-1j*m*s_*a;q=abs(np.fft.ifft(A))**2+abs(np.fft.ifft(B_))**2;return (q*x).sum(),np.sqrt((q*x*x).sum())
print('5. middle and spread after time 0, 50, 100:');[print('   %-34s'%nm,[tuple(round(float(z)+0.,2) for z in run(m,t)) for t in(0,50,100)]) for nm,m in(('two free halves (mass 0)',0.),('turned round at rate 1',1.),('turned round at rate 0.1',.1))];out['rest']={str(m):[run(m,t)[1] for t in(0,50,100)] for m in(0.,1.,.1)}
json.dump(out,open('handoff.json','w'),indent=1,default=float)
