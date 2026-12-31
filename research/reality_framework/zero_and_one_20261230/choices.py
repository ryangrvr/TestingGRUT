"""Which choices are left? The outer sign, the unchanged state, and the masses.   python choices.py"""
import io,contextlib,json
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):import second as s
X,G,N,P,Jm,J0,par,Qe,B=s.X,s.G,s.N,s.P,s.Jm,s.J16,s.par,s.Qe,s.B;out={};E=np.eye(32);i=np.linalg.multi_dot([X[k] for k in s.nine]);nm=lambda a:float(np.linalg.norm(a)**2);c=lambda a,b:a@b-b@a
print('1. the sign outside: "times u" against the common i %.0f, the mirrored one %.0f; the i leads from inside to outside: %s -> the inside and the i fix the sign outside'%(nm(c(J0,i)),nm(c(Jm,i)),np.allclose(par@i,-i@par)));out['sign']=[nm(c(J0,i)),nm(c(Jm,i))]
rk=lambda R:int(np.linalg.matrix_rank(np.array(R),tol=1e-9));left=lambda v:s.keep(G,v)
r=np.random.default_rng(0);cnt=max(len(left(r.normal(size=32))) for _ in range(50));print('2. unchanged state: any at random leaves',cnt,'; a light one of one half',len(left(s.e)))
C2=-sum(m@m for m in s.col);u,w,v=np.linalg.svd(C2);T=u[:,w>1e-9]@u[:,w>1e-9].T;wk=s.weak;Rw=[m for m in s.comb(wk,np.array([(m@P[0]).ravel() for m in wk]).T)];h=sum(x*m for x,m in zip(r.normal(size=8),s.col));t3=sum(x*m for x,m in zip(r.normal(size=3),Rw));M=-(h@h)*1.0-(t3@t3)*0+(-Jm@t3)*.37+(-Jm@h)*2.1;V=np.linalg.svd(T@P[1])[0][:,:12];ev,U=np.linalg.eigh((V.T@(M+M.T)@V)/2);q=V@U[:,0]
K=left(q);ker=s.null(np.vstack(K));print('   one right quark of one color and one kind leaves %d; states that all of these leave alone: %d numbers (one line)'%(len(K),len(ker)));out['quark']=[len(K),len(ker)]
more=0
for _ in range(200):
    g=sum(x*m for x,m in zip(r.normal(size=len(G)),G));k=s.null(np.vstack(K+[g]));more+=len(k)>0
print('   can one more carrier be added so that a state still stays the same:',more>0,'-> so "one state stays the same" alone does not give twelve. It takes "and as many carriers as possible"')
e2=np.array([[0,1],[-1,0.]]);k2=lambda a,b:np.kron(a,b);sx,sz=np.array([[0,1],[1,0.]]),np.diag([1.,-1]);I2=np.eye(2);S=[k2(i,sx)/2,k2(i,sz)/2,k2(E,e2)/2];Kk=[k2(i,I2)@z for z in S];Ms=[k2(par,e2),k2(par@i,e2)]
print('3. the bare link: respects turns and speeds %s; gets a minus on exchange %s; gives every kind the same mass: %s'%(all(np.allclose(a.T@m+m@a,0) for m in Ms for a in S+Kk),all(np.allclose(m,-m.T) for m in Ms),all(np.allclose(m.T@m,np.eye(64)) for m in Ms+[(Ms[0]+Ms[1])/2**.5])))
D=-Jm@s.y;vals=[-1,0,-1/3,2/3];allv=[-1,0,-1/3,2/3,-1/2,1/6];Pr=[]
for a in vals:
    p=E.copy()
    for b in allv:
        if b!=a:p=p@(D-b*E)/(a-b)
    Pr.append(k2(p,I2))
L=[Ms[0]@p+p.T@Ms[0] for p in Pr];print('   but it falls into %d separate links of rank %s (electron, neutrino, down, up), together the bare one: %s; each respects space %s, gets a minus %s, and the number quarks minus electrons %s'%(rk([l.ravel() for l in L]),[rk(l) for l in L],np.allclose(sum(L),Ms[0]),all(np.allclose(a.T@l+l@a,0) for l in L for a in S+Kk),all(np.allclose(l,-l.T) for l in L),all(np.allclose(k2(B,I2).T@l+l@k2(B,I2),0) for l in L)));out['links']=[rk(l) for l in L]
un=[k2(m,I2) for m in s.m9];print('   the nine carriers without mass allow each of them by itself: %s; the inner eight changes do: %s'%(all(np.allclose(m.T@l+l@m,0) for l in L for m in un),all(np.allclose(k2(X[a],I2).T@l+l@k2(X[a],I2),0) for l in L for a in range(8))));json.dump(out,open('choices.json','w'),indent=1)
