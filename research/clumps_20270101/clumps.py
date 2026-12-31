"""Into what clumps does the dark matter of GRUT 1.0 fall? No number is added.   ZERO_AND_ONE=<folder zero_and_one_20261230> python clumps.py"""
import os,sys,json,numpy as np;sys.path.insert(0,os.environ['ZERO_AND_ONE'])
from scipy.optimize import brentq
from yardstick_burst import burst,longwise,k6,M
from shake_numbers import world
MeV=M*1e9;H0=1.4562e-33;OmD=.2643;rc=3*H0**2*MeV**2;T0=2.35e-4;hc=1.97327e-7;AU=1.495979e11;pc=3.0857e16;Ms=1.98847e30;G=6.6743e-11;hb=1.054572e-34;c=2.99792458e8;eV=1.602177e-19
gt=np.array([[.05,14.5],[.15,26.],[.2,45.],[.3,60.],[.5,66.],[1.,73.5],[2.,81.],[5.,86.],[1e2,100.],[1e3,106.75]]);g=lambda T:np.interp(np.log(T/1e9),np.log(gt[:,0]),gt[:,1])     # light kinds at warmth T (eV)
I,q=longwise();K,E=q[:,0],q[:,1]                                     # his waves: share of each wave length (k in units of the edge when the growth is as fast as the weight), for a constant weight and constant growth in the burst
def track(e,o):                                                      # the swing and the growth during the burst, against steps before the end
    lU=lambda x:2*k6*np.cosh(k6*x)/(np.sinh(k6*x)-e);x,n=o['q'],o['steps'];N,B,U=[],[],[]
    while n>.5:N.append(n);B.append(np.sinh(k6*x));U.append((np.sinh(k6*x)-e)**2);x-=.02*lU(x);n-=.02
    N,B,U=map(np.array,(N,B,U));H=o['H']*np.sqrt(U/U[0]);return (lambda s:np.interp(s,N[::-1],B[::-1])),(lambda s:np.interp(s,N[::-1],H[::-1]))
def dark(e,k):
    o=world(e,k);b,H=track(e,o)
    def share(m):
        T=brentq(lambda T:np.sqrt(np.pi**2/90*g(T))*T*T/MeV-m,1e3,1e15);x=T0/T*(3.91/g(T))**(1/3);ke=K*x*m;N=o['steps']-np.log(ke/3.197e-31)+np.log(H(o['steps']-np.log(ke/3.197e-31))/o['H']);w=E*(H(N)*1e9/2/np.pi)**2*(1+e*e)/(1+b(N)**2);return np.trapezoid(w,np.log(K))*m*m*x**3/rc,T,x,w,N
    m=10**brentq(lambda y:share(10**y)[0]-OmD,-13,-3);s,T,x,w,N=share(m);i=np.argmax(w);return dict(o,m=m,Tst=T/1e9,x=x,w=w,N=N[i],kp=K[i]*x*m)
def lumps(D,n=700):                                                  # unevenness of the dark matter: two waves of the field, q and p, make one of the density, k (arXiv 1504.02102). on a grid in log q, log p
    lk=np.log(K);w=D['w']/np.trapezoid(D['w'],lk);x=np.linspace(lk[0],lk[-1],n);d=x[1]-x[0];a=np.exp(x);f=np.exp(np.interp(x,lk,np.log(w)));Q,Pp=np.meshgrid(a,a,indexing='ij');ff=f[:,None]*f[None]/(Q*Pp)**3;out=[]
    for k in K:
        ok=(Pp>abs(Q-k))&(Pp<Q+k);out.append(k*k/4*np.sum(np.where(ok,(k*k-Q*Q-Pp*Pp)**2*ff,0))*d*d)
    return np.array(out)
cores=lambda m:(.05*5.2e-23*m**-1.5,2.3e-23*2.5**-.75*m**-1.5,.5*5.2e-23*m**-1.5)          # lightest, typical (when all was 2.5 times larger than at equality), heaviest dense core, in suns: simulations of arXiv 2203.10100, eqs. 34, 35
halos=lambda m:(1.5e-19*m**-1.5,3e-19*m**-1.5)                       # looser clumps, z = 10 to 15: the same, eq. 43
usual=lambda H:6e-6*(1e14/H)**4                                       # the same kind of dark wave, but with a weight that never changed
def show(e,k):
    D=dark(e,k);m=D['m'];d2=lumps(D,900);kph=K*D['x']*m/hc;L=2*np.pi/kph[np.argmax(D['w'])];mk=m*eV/c**2;lo,mi,hi=cores(m);R=3.9*hb**2/(G*mi*Ms*mk**2)
    print('   weight %.2e eV. It begins to swing at %.2f GeV. Waves of most of it: %.1e km today = %.2f light years, left the edge %.1f steps before the end'%(m,D['Tst'],L/1e3,L/9.461e15,D['N']))
    print('   unevenness of the density, squared: largest %.2f, at waves %.1f times shorter ; for long waves %.2f x (size of the edge / wave)^3'%(d2.max(),kph[np.argmax(d2)]/kph[np.argmax(D['w'])],np.mean(d2[6:12]/K[6:12]**3)))
    print('   dense cores: %.0e to %.0e suns, typically %.1e = %.1e kg, radius %.1f times the distance to the sun'%(lo,hi,mi,mi*Ms,R/AU));print('   looser clumps around them: %.1e to %.1e suns = %.1f to %.1f times the Earth'%(*halos(m),*[h/3.003e-6 for h in halos(m)]))
    k1=D['x']*m/hc*(1/np.mean(d2[6:12]/K[6:12]**3))**(1/3);rhoD=OmD*rc*eV/hc**3/c**2;M0=4/3*np.pi*(np.pi/k1)**3*rhoD/Ms;print('   scale of the first lumps as in arXiv 1908.01773, eq. 1: M0 = %.1e suns. Their flicker of magnified stars works for 1e-13 to 1e-6 (they take 5e-10 as their main case)'%M0)
    n=.0107/mi*.1;print('   if a tenth of it is in cores: one in a cube of %.0f times the distance to the sun, and one crosses the way of the Earth about every %.0e years'%((1/n)**(1/3)*pc/AU,1/(n*np.pi*(AU/pc)**2*240e3*3.156e7/pc)));kc=10/3.0857e22;print('   at sizes that are measured in the sky (10 per Mpc) the clumping adds %.0e: far too little to be seen'%(np.mean(d2[6:12]/K[6:12]**3)*(kc*hc/(D['x']*m))**3))
if __name__=='__main__':
    print('A. GRUT 1.0 with k = 1.3 and the mixed piece at 90:');show(90.,1.3);rows=[];print('B. along the line of the three numbers (k = 1.3):')
    for e in(3e3,113.,95.,84.,77.):
        D=dark(e,1.3);m,u=D['m'],usual(D['H']);rows.append(dict(e=e,slant=D['ns'],ripples=D['r'],weight=m,core=cores(m),halo=halos(m),usual_weight=u,usual_core=cores(u)[1],usual_halo=halos(u)));print('   slant %.4f, ripples %.4f: weight %.1e eV, cores %.1e suns, looser clumps %.1e to %.1e suns  | weight that never changed: %.0e eV, looser clumps %.0e suns'%(D['ns'],D['r'],m,cores(m)[1],*halos(m),u,halos(u)[1]))
    a=[dark(90.,k)['m'] for k in(1.13,1.5)];print('   k from 1.13 to 1.5 changes the weight by %.0f in 100'%(100*abs(a[1]/a[0]-1)))
    print('C. seen by timing pulsars, if the weight is below about 1e-7 eV (arXiv 2012.09857, next large telescope). GRUT: %.0e. The kind with a weight that never changed cannot be lighter than %.0e, with ripples below 0.034'%(rows[2]['weight'],usual(1.55e13*np.sqrt(.034/.0039))));json.dump(rows,open('clumps.json','w'),indent=1,default=float)
