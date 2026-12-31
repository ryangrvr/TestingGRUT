"""The tie that says 'different' without choosing families by hand.   ZERO_AND_ONE=<builder's folder> python third.py      (uses his net() and world() unchanged)"""
import os,sys,io,contextlib,json,numpy as np;sys.path.insert(0,os.environ['ZERO_AND_ONE'])
src=open(os.path.join(os.environ['ZERO_AND_ONE'],'different_matter.py')).read().split("A,B=tie(")[0];exec(src)            # his definitions only
rng=np.random.default_rng(11)
print('A. two different families joined: how many ways, N(N-1)/2 =',{N:N*(N-1)//2 for N in range(1,6)},'. As many as families, or just one that prefers none: only N = 3 and N = 2')
H=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));U=np.linalg.qr(H)[0];a=rng.normal(size=3)+1j*rng.normal(size=3);print('   three families mixed at will: the pair behaves as the opposite of the third, off by %.0e'%np.abs(U@tie(a)@U.T-np.linalg.det(U)*tie(U.conj()@a)).max())
# two loops: H and the heavy ones can still mix through quarks (three light ties in a row). weights at 1e12 GeV, mixing as measured
V=np.array([[.9743,.2250,.0037],[.2249,.9735,.0418],[.0086,.0411,.9991]]);Yu=np.diag([3e-6,1.5e-3,.45]);Yd=V@np.diag([7e-6,1.4e-4,6.5e-3])@V.T;L2=Yd@Yd.conj().T@Yu
two=lambda Y:sum(6*(abs(np.trace(y['q'].conj().T@L2))+abs(np.trace(y['p'].conj().T@L2)))*np.linalg.norm(y['n'],2) for y in Y)/(16*np.pi**2)**2/yn
def many(f,n=12000):
    ok=[];mx=0;best=[]
    for _ in range(n):
        M,Y,k,ka,lab=f()
        if M[1]/M[0]<1.2:continue
        s,N,T=world_l(M,Y,k,ka,lab)
        if N>3.13 or M[0]<8*T:continue
        c=heavy(Y)+two(Y)
        if c<1:
            mx=max(mx,abs(s)/need)
            if abs(s)>need:ok.append((M[0],M[1],k,N,T,abs(s)/need,c,max(np.abs(Y[r]['n']).max() for r in(0,1))))
    return len(ok)/n,mx,np.array(ok)
def world_l(M,Y,k,ka,lab):                                          # as his world(), with lab families of each heavy relation
    G=[lab*(1-2*(x/m)**2-6*q)**2*np.sqrt(max(0,1-4*(x/m)**2)) for x,q in zip(M,ka)];one=k6**2*m**3/(32*np.pi*Mp**2);tot=(6*k-1)**2+1+sum(G);dark=1/tot;T=(90/np.pi**2/g)**.25*np.sqrt(one*tot*Mp);sur=0;nu=0
    for a in(0,1):e,p=net(M,Y,a);sur+=G[a]/tot*e;nu+=G[a]/tot*p/2
    T*=(1-dark-nu)**.25;return 3*T/4/m*sur,3.044+F*(dark+nu)/(1-dark-nu),T
unit=lambda:(lambda v:v/np.linalg.norm(v))(rng.normal(size=3)+1j*rng.normal(size=3));s_=lambda:cplx(10**rng.uniform(-4,-.3));wt=lambda:(np.sort(10**rng.uniform(np.log10(4e11),np.log10(.45*m),2)),rng.uniform(1.13,1.5),rng.uniform(0,.3,2))
def free(e_on,p_on=True):
    def f():M,k,ka=wt();return M,[dict(n=s_()*tie(unit()),e=s_()*tie(unit())*e_on,q=s_()*tie(unit()),p=s_()*tie(unit())*p_on) for _ in(0,1)],k,ka,1
    return f
R={};show=lambda nm,q:(R.__setitem__(nm,q[:2]),print('   %-86s enough matter in %5.2f of 100 worlds, at most %.3g times what is needed'%(nm,100*q[0],q[1])))
print('B. families drawn at random, no chance cancellation at all (his rules: fewer than 3.13 kinds, k 1.13 to 1.5):');show('the heavy ones touch electron, muon and tau as well (as he had it)',many(free(1)));q=many(free(0));show('they do not touch electron, muon and tau',q);show('they touch only the upper ones: up kind and halves without force',many(free(0,0)))
print('   where it works: lighter one %.0e to %.0e GeV, kinds of neutrinos %.2f to %.2f, tie to the halves without force %.3f to %.3f, heat %.0e'%(*np.percentile(q[2][:,0],[5,95]),*np.percentile(q[2][:,3],[1,99]),*np.percentile(q[2][:,7],[5,95]),np.median(q[2][:,4])))
print('   how weakly they have to touch the electron kind, if they touch the halves without force with 0.02: below %.0e'%(yn*16*np.pi**2/2/1e-2/.02))
# C. nothing chosen: every two families joined by the one that carries the name of the third, all with one strength y; the two kinds by three steps as the algebra gives them (quarks 1, light 1) and (1, -3)/sqrt 3
a3=lambda mu:1/(1/.118+7/2/np.pi*np.log(mu/91.2));r=lambda mu:(a3(mu)/a3(2.435e18))**(4/7)*np.exp(2/3*.15/16/np.pi**2*np.log(2.435e18/mu));print('C. the strong force makes the ties of quarks stronger on the way down from the finest size: at 1e12 GeV by a factor %.2f'%r(1e12))
def fixed(split=True):
    def f():
        M,k,ka=wt();ka=np.array([0.,0.]);y=10**rng.uniform(-3,-.3);t,ph=rng.uniform(0,np.pi/2),rng.uniform(0,2*np.pi);W=np.array([[np.cos(t),np.sin(t)*np.exp(1j*ph)],[-np.sin(t)*np.exp(-1j*ph),np.cos(t)]]);cq=y*np.array([1,1/3**.5])*(r(M[0]) if split else 1);cn=y*np.array([1,-3**.5]);z=tie(np.eye(3)[0]);return M,[dict(n=(W@cn)[i]*z,q=(W@cq)[i]*z,e=0*z,p=0*z) for i in(0,1)],k,ka,3
    return f
show('quarks and light parts alike at every size',many(fixed(False),3000));q=many(fixed(),3000);show('alike at the finest size, and then only what the strong force does',q)
if len(q[2]):print('   where it works: lighter one %.0e to %.0e GeV, k %.2f to %.2f, kinds of neutrinos %.3f to %.3f, tie %.3f to %.3f'%(*np.percentile(q[2][:,0],[5,95]),*np.percentile(q[2][:,2],[0,100]),*np.percentile(q[2][:,3],[0,100]),*np.percentile(q[2][:,7],[5,95])))
print('   (it has to be so: the two kinds have nothing in common, so their quark part and their light part always point against each other, and no phase is left)')
def named(kinds):
    def f():
        M,k,ka=wt();ka=ka*0;z=tie(np.eye(3)[0]);return M,[dict(n=s_()*z,q=s_()*z,p=s_()*z*(kinds>2),e=0*z) for i in(0,1)],k,ka,3
    return f
print('D. no family chosen, but the strengths may differ from kind to kind, as those of the light relation do:');q=many(named(2),20000);show('upper ones only (up kind and halves without force): 4 strengths, 1 phase, 2 weights = 7 numbers',q)
print('   where it works: lighter one %.0e to %.0e GeV, k %.2f to %.2f, kinds of neutrinos %.3f to %.3f, tie to the halves without force %.3f to %.3f'%(*np.percentile(q[2][:,0],[5,95]),*np.percentile(q[2][:,2],[0,100]),*np.percentile(q[2][:,3],[0,100]),*np.percentile(q[2][:,7],[5,95])));show('all but the electron kind: 6 strengths, 3 phases, 2 weights = 11 numbers',many(named(3)))
json.dump(R,open('third.json','w'),indent=1)
