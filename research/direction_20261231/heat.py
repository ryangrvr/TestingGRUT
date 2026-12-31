"""Into what does the swing fall apart, if the dark thing is the twist itself? One number k (how the Higgs relation meets the mirrored turning) decides heat, slant, ripples and extra light.
ZERO_AND_ONE=<builder's folder> python heat.py"""
import os,sys,json,numpy as np,sympy as sp;sys.path.insert(0,os.environ['ZERO_AND_ONE'])
from scipy.optimize import brentq
from yardstick_burst import burst,k6,M,g
# A. the coupling to a relation of weight one is fixed: |Dh|^2 with Dh = dh + (v/3) h and v = -(3/4) d ln(1+b^2)  ->  sqrt(1+b^2) (d chi)^2, chi = h (1+b^2)^(-1/4)
x=sp.symbols('x');h,b=[sp.Function(n)(x) for n in('h','b')];D=sp.diff(h,x)-sp.diff(sp.log(1+b**2),x)/4*h;ch=h*(1+b**2)**sp.Rational(-1,4);print('A. Dh^2 = sqrt(1+b^2) (d chi)^2:',sp.simplify(D**2-sp.sqrt(1+b**2)*sp.diff(ch,x)**2)==0)
# near rest: b = sinh(k6 q): sqrt(1+b^2) = cosh -> 1 + k6 q/M ; 1+b^2 -> 1 + 2 k6 q/M (for large e). A term -(G/2) q (d s)^2/M gives rate G^2 m^3/(128 pi M^2) for each real part s
rate=lambda G,m:G*G*m**3/(128*np.pi*M*M)
def world(e,k,Trh=None):
    T=Trh or 3e10
    for _ in range(30):
        o=burst(e,T);m,H=o['m'],o['H'];U=3*H*H;bs=np.sinh(k6*o['q']);tilt=k6*np.sqrt(1+e*e)/(e-bs)                         # m^2 = 2 U tilt^2
        rel=8*U*tilt/k6*k/m**2                                                                                              # k-term: hill C (b-e-s h^2)^2 with 12 k H^2 = 4 C s (e-b) in the burst; at rest L has +2 C s db h^2, the fixed term gives -(k6 m^2/4M) q h^2: opposite signs, zero at k = 1/6
        GH=max(4*rate(k6*(1-rel),m),1e-300);GW=rate(2*k6*e/np.sqrt(1+e*e),m);Tn=(90/np.pi**2/g)**.25*np.sqrt((GH+GW)*M)*(GH/(GH+GW))**.25
        if Trh or abs(Tn/T-1)<1e-6:break
        T=Tn
    dN=GW/GH*(8/7)*(11/4)**(4/3)*(g/2)*(43/11/g)**(4/3);return dict(k=k,e=e,T=T,ns=o['ns'],r=o['r'],N=o['N'],m=m,H=H,ratio=GW/GH,extra=dN,amp=1-rel,mu=k6*rel*m*m/2/M)
if __name__=='__main__':
    print('B. without k: the swing falls into the dark wave as often as into the Higgs relation. Each of the 4 parts of H and the 1 lengthwise wave:');o=world(90.,0.);print('   ratio %.3f, heat %.1e GeV, extra kinds of neutrinos %.2f  (measured 2.99 +- 0.07 against 3.04: excluded)'%(o['ratio'],o['T'],o['extra']))
    print('C. with k (> 0, or the Higgs relation is not held down in the burst):');S=[]
    for k in(.06,1/6,.3,.5,.8,1.,1.2,1.4,1.65,2.,3.,5.):
        o=world(90.,k);S.append(o);print('   k %.2f: heat %.1e GeV, extra kinds %.3f -> %.2f in all | slant %.4f ripples %.4f'%(k,o['T'],o['extra'],3.044+o['extra'],o['ns'],o['r']))
    kk=brentq(lambda k:world(90.,k)['extra']-(2.99+2*.07-3.044),.3,20);kn=brentq(lambda k:world(90.,k)['extra']-.05,.3,20);print('   allowed at 2 sigma: k > %.2f, heat > %.1e GeV. An extra of 0.05 stands for k = %.2f'%(kk,world(90.,kk)['T'],kn))
    print('   the two ways cancel at k = %.4f (1/6 = 0.1667: there the Higgs relation does not feel the scale at all)'%brentq(lambda k:world(90.,k)['amp'],.05,.4));print('D. ripples against slant, once the heat is not free (k from %.2f to 1.65) and as the builder had it (heat 1e9 to 1e14):'%kk);L={}
    for want in(.963,.9682,.9705,.9728):
        row=[]
        for f in(lambda e:world(e,kk),lambda e:world(e,1.65),lambda e:burst(e,1e9),lambda e:burst(e,1e14)):
            try:e=np.exp(brentq(lambda y:f(np.exp(y))['ns']-want,np.log(55),np.log(3e6)));row.append((e,f(e)['r']))
            except Exception:row.append((np.nan,np.nan))
        L[want]=row;print('   slant %.4f: ripples %.5f to %.5f (mixed piece %.0f to %.0f) | before %.4f to %.4f'%(want,row[0][1],row[1][1],row[0][0],row[1][0],row[2][1],row[3][1]))
    print('E. pull of the swing on the size of the Higgs relation (one loop, coupling/4 pi; without k there is none):');[print('   k %.1f: %.0e GeV against 88 GeV -> has to cancel to 1 part in %.0e'%(k,world(90.,k)['mu']/4/np.pi,(world(90.,k)['mu']/4/np.pi/88.4)**2)) for k in(1.2,3.)]
    json.dump(dict(rows=S,k2sigma=kk,line={str(a):b for a,b in L.items()}),open('heat.json','w'),indent=1,default=float)
