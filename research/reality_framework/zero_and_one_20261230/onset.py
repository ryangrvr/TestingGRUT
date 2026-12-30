"""The ring of five, begun early enough for all waves that we see. After the reviewer's objection.   python onset.py
Five states (reviewer): 0++--, 0+-+-, 0+--+, last pair direct D, last pair second-hand S. u: second-hand through an empty middle, v: through an occupied one.
The begin lies L before the pivot 0.05/Mpc, in powers of 2.718 of the wave number. An event at the time when the edge was 1/K makes a sphere of radius 1/K:
P(k) = Int dlnx g(x) D(K = k/x), g ~ x^3 W(x)^2, W the ball. Nothing before the begin."""
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
E=np.array([2,2,2,1,1.])
def rates(u,v):R=np.zeros((5,6));R[0,3]=u;R[0,4]=1+2*v;R[1,3]=2+u;R[1,4]=1;R[2,3]=2;R[2,4]=2*v;R[3,5]=1;R[4,5]=u;return R
W=lambda x:np.where(x<1e-2,1-x*x/10,3*(np.sin(x)-x*np.cos(x))/np.maximum(x,1e-9)**3)
class Ring:
    def __init__(s,u,v,left=55.,n0=(1/3,1/3,1/3,0,0)):
        R=rates(u,v);out=R.sum(1);A=np.zeros((6,6));order=[3,4,0,1,2]
        for i in order:
            for j in order:
                A[i,j]=(E[i]*E[j]+sum(R[i,k]*A[k,j] for k in(3,4,5) if R[i,k])+sum(R[j,k]*A[i,k] for k in(3,4,5) if R[j,k]))/(out[i]+out[j])
        s.R,s.out,s.A=R,out,A[:5,:5];s.a,s.c=np.nonzero(R);s.r=R[s.a,s.c];s.n0=np.array(n0,float)
        t=np.r_[0,np.geomspace(1e-5,30/min(u,1),6000)];s.t=t;G=R[:,:5].T-np.diag(out);w,V=np.linalg.eig(G);n=(V[None]*np.exp(np.outer(t,w))[:,None,:]@np.linalg.solve(V,s.n0)).real;s.n=np.maximum(n,0)
        M=s.n@E;I=np.c_[s.n@s.A,np.zeros(len(t))];s.F=np.einsum('ij,ij->i',s.n,I[:,:5]);d=I[:,s.a]-I[:,s.c];s.D=4*(s.n[:,s.a]*s.r*d*d).sum(1)/M**2;s.M=M
        s.S=(s.n[:,s.a]*s.r*(E[s.a]-np.r_[E,0][s.c])).sum(1)
    def spectrum(s,L,k,left=55.):
        """L: logarithm of the pivot over the wave number at the begin; k relative to the pivot. returns P(k), kappa, share of energy left at the pivot, unbroken?"""
        def miss(lk):                                    # kappa so that the pivot has `left` steps to go
            ka=np.exp(lk);N=(s.F[0]-s.F)/ka;q=N+.5*np.log(s.M/s.M[0]);j=int(np.argmax(q));return np.interp(L,q[:j+1],s.F[:j+1])/ka-left
        lk=brentq(miss,np.log(s.F[0]/(left+L+40)),np.log(s.F[0]/(left*.7)));ka=np.exp(lk);N=(s.F[0]-s.F)/ka;q=N+.5*np.log(s.M/s.M[0]);j=int(np.argmax(q))
        x=np.geomspace(1e-3,1e4,30000);g=x**3*W(x)**2;dl=np.log(x[1]/x[0]);g/=g.sum()*dl
        P=[np.sum(g*np.interp(np.log(kk)+L-np.log(x),q[:j+1],s.D[:j+1]/ka,left=0))*dl for kk in k]
        e=ka*s.S/(2*s.M**3);z=np.argmax(e>1);return np.array(P),ka,np.interp(L,q[:j+1],s.M[:j+1])/s.M[0],bool((e[z:]>1)[s.M[z:]>1e-3*s.M[0]].all())
def read(R,L):                                           # color and its change at the pivot, over the range that the sky measures best
    h=1.;P,ka,m,ok=R.spectrum(L,np.exp([-2*h,-h,0,h,2*h]));l=np.log(P);return 1+(l[3]-l[1])/(2*h),(l[3]-2*l[2]+l[1])/h**2,ka,m,ok
if __name__=='__main__':
    R=Ring(1/41,1/41);D0=R.D[0]/(R.F[0]/55);h=(np.log(R.D[2])-np.log(R.D[0]))/(R.F[0]-R.F[2])*R.F[0]/55;print('as before, begin at the pivot, local: color %.4f'%(1+h))
    out={}
    for nm,f in(('middle does not matter (v=u)',lambda u:u),('never through an occupied middle (v=0)',lambda u:0.),('occupied middle as fast as direct (v=1)',lambda u:1.)):
        for L in(3.2,6,8,10,15,25):
            S=np.geomspace(1.001,400,60);C=[]
            for s in S:
                try:C.append(read(Ring(1/s,f(1/s)),L)[0])
                except ValueError:C.append(np.nan)
            C=np.array(C);row=[]
            for t in(.9728,.9682):
                for i in np.where((C[:-1]>t)&(C[1:]<=t))[0][:1]:
                    s=np.exp(brentq(lambda l:read(Ring(np.exp(-l),f(np.exp(-l))),L)[0]-t,np.log(S[i]),np.log(S[i+1]),xtol=1e-3));c,r,ka,m,ok=read(Ring(1/s,f(1/s)),L);P=Ring(1/s,f(1/s)).spectrum(L,np.array([.002/.05,1.]))[0];row.append((t,s,r,P[0]/P[1]/np.exp((t-1)*np.log(.04)),ok))
            out[f'{nm} {L}']=[[float(x) for x in y] for y in row];print(nm,'| begin %.1f before the pivot | reddest %.4f |'%(L,np.nanmin(C)),'; '.join('color %.4f: slowness %.0f, change %+.4f, wave 0.002 against straight line %.2f%s'%(y[0],y[1],y[2],y[3],'' if y[4] else ' (burst broken)') for y in row) or 'not reached',flush=True)
    json.dump(out,open('onset.json','w'),indent=1)
