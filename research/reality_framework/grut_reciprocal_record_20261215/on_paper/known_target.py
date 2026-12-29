"""How much does one kind of our matter weaken the force each time the wave gets twice as long? In a calm endless world of cells in rows, against what is known for one light kind with one unit of charge: log 2 / 6 pi^2. For TOGETHER.md. No draws: the sum over all histories to second order in the wave.
python known_target.py check    against the whole weight, taken apart in a small world
python known_target.py          writes known_target.json"""
import sys,os,json,time
ARG16=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import coexist as c;np=c.np
o=c.World([1,1,1,1],0);n=4*o.n;TARGET=np.log(2)/6/np.pi**2
def put(f1,f2):A=np.zeros((o.n,4,o.n,4),complex);np.add.at(A,(o.i,slice(None),o.j),o.h1*f1[:,None,None]);np.add.at(A,(o.j,slice(None),o.i),o.h2*f2[:,None,None]);return o.g5[:,None]*A.reshape(n,n)
def level(p,rho):# the turned rule for waves p of matter: its states, and what undoes the kept-apart rule
    e=np.exp(1j*o.D@p);H=put(e,e.conj());H[np.arange(n),np.arange(n)]+=o.g5*(o.base-rho);w,u=np.linalg.eigh(H);s=np.sign(w);D=(np.eye(n)+o.g5[:,None]*((u*s)@u.conj().T))/2;return w,u,s,np.linalg.inv(D)
def answer(p,k,rho,pol=0,still=False):# second order in a wave k that swings along pol: the part of matter that starts as p, over k^2
    k=np.zeros(4) if still else k;b=o.D[:,pol]*np.sinc(o.D@k/2/np.pi);w,u,s,I=level(p,rho);a=abs(w);op=s[:,None]!=s[None];f2=np.where(op,2/(a[:,None]+a[None]),0);e=np.exp(1j*o.D@p);H2=put(-.5*b*b*e,-.5*b*b*e.conj());E2=(u.conj().T@H2@u)*f2;first=0
    for sg in(1,-1):
        w1,u1,s1,I1=level(p+sg*k,rho);a1=abs(w1);e=np.exp(1j*o.D@(p+sg*k/2));H1=put(1j*b*e,-1j*b*e.conj())/2**.5;M=u1.conj().T@H1@u;g=np.where(s1[:,None]!=s[None],2/(a1[:,None]+a[None]),0);E1=u1@(M*g)@u.conj().T;D1=o.g5[:,None]*E1/2;Db=o.g5[:,None]*E1.conj().T/2;first+=np.einsum('ij,ji->',I@Db,I1@D1)
        # there and back again: the second divided difference of the sign
        G=M*g;Ga=G.conj().T;Mc=M.conj().T;same=~op;A=-(Ga@G)/2*s[:,None]*same;P=1/(a[:,None]+a[None]);k1=(Mc*(s[:,None]==s1[None]))@G;k2=Ga@(M*(s1[:,None]==s[None]));E2+=A+np.where(op,s[:,None]*P*(k2-k1),0)
    D2=o.g5[:,None]*(u@E2@u.conj().T)/2;return -2*(np.einsum('ij,ji->',I,D2)-first/2).real/(1. if still else k@k)
def steady(p,k,rho):# a constant field turns nothing, so its own answer adds up to nought. Taken off at both sharp places, it leaves a smooth sum
    return answer(p,k,rho)-(answer(p,k,rho,still=True)+answer(p+k,k,rho,still=True))/2/(k@k)
if __name__=='__main__' and ARG16[1:]==['check']:
    for T,rho in((2,4.),(3,4.),(2,1.)):
        W=c.World([1,1,1,T],0);tw=np.array([.31,.17,.43,.21]);k=np.array([0,0,0,2*np.pi/T]);h=2e-3;B=h*2**.5*W.D[:,0]*np.cos(W.x@k)*np.sinc(W.D@k/2/np.pi);th=W.D@(2*np.pi*tw/W.box);l=lambda x:W.ends(W.rule(x),rho)[1];whole=-(l(th+B)+l(th-B)-2*l(th))/h**2/(k@k)/T;mine=np.mean([answer(2*np.pi*(tw+[0,0,0,m])/W.box,k,rho) for m in range(T)]);u=[2*np.pi*(tw+[0,0,0,m])/W.box for m in range(T)];print('length',T,'depth',rho,'whole weight %.6f, second order %.6f'%(whole,mine))
def part(a):
    k,rho,q=a;return np.mean([steady(x-k/2,k,rho)*j for x,j in q])
if __name__=='__main__' and len(ARG16)==1:
    from multiprocessing import Pool
    from scipy.stats import qmc
    O=[];t=time.time()
    with Pool(int(os.environ.get('CORES',4))) as p:
        for rho in(4.,1.):
            last=None
            for L in(4,8,16,32):
                k=np.array([0,0,0,2*np.pi/L]);v=[]
                for sc in range(4):
                    y=qmc.Sobol(4,seed=100*L+sc).random(1024)-.5;z=.02+.3/L;f=lambda y:np.sign(y)*z*((1+.5/z)**(2*abs(y))-1);j=np.prod(2*z*np.log(1+.5/z)*(1+.5/z)**(2*abs(y)),1);X=2*np.pi*f(y);v.append(np.mean(p.map(part,[(k,rho,list(zip(X[i::32],j[i::32]))) for i in range(32)])))
                m,e=np.mean(v),np.std(v)/3**.5;O.append(dict(depth=rho,length=L,answer=float(m),error=float(e)));print('depth',rho,'wave length',L,'answer %.5f +- %.5f'%(m,e),'' if last is None else 'more than at half the length %.5f +- %.5f, known %.5f'%(m-last[0],np.hypot(e,last[1]),TARGET),'%.0fs'%(time.time()-t),flush=True);last=(m,e)
    json.dump(O,open(f'{HERE}/known_target.json','w'),indent=1)
