"""If organizing makes real light during the burst, what happens to the pattern in the oldest light?
WARNING: with "made" the result depends on where the calculation starts. No strength, color or ripples may be quoted from it. See THIRD.md, section 4.   python bath.py made | "takes part"
Densities in units of the first one: v the undecayed part (pressure -v), r the light (pressure r/3), T = v+r, z = 1/T-1, y = r/T.
The review's history: z' = z^2(1-y), y = (z/(z+2))^2. The light is here a quantity of its own. Two ways to say who sets the pace:
  made  : the pace depends on the whole only (on how far the outside has grown). Light is what comes out.
  takes part : the pace depends on the light that is there. Same history, other answer to a disturbance.
Around the edge: energy and momentum of the light, force from the total pressure, gravity neglected (it is small in the burst);
after that each patch is a world of its own (steps to a fixed density)."""
import json,sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
A=2.1e-9;GEV=1/2.435e18;Zend=2+2*2**.5;g=106.75
Y=lambda T:((1-T)/(1+T))**2
def Q(kind,v,r):
    T=v+r;y=Y(T) if kind=='made' else r/T;w=T*(1-Y(T)) if kind=='made' else v;return 8*w*y/(1+T)
left=lambda z:-(1/Zend-1/z+np.log((1+z)/(1+Zend))/4)                                     # steps from z to the end of the burst
def track(z):T=1/(1+z);y=(z/(z+2))**2;return T*(1-y),T*y
def flow(kind):return lambda N,s:[-Q(kind,np.exp(s[0]),np.exp(s[1])),0]
def steps(kind,v,r,Tf=1e-5):                                                              # steps until the density has fallen to Tf
    f=lambda N,s:[-Q(kind,s[0],s[1]),-4*s[1]+Q(kind,s[0],s[1])];e=lambda N,s:np.log((s[0]+s[1])/Tf);e.terminal=True
    return solve_ivp(f,(0,400),[v,r],events=e,rtol=1e-12,atol=1e-22,method='DOP853').t[-1]
def answer(kind,z,HT,Hr,etas,lump,keeps,ki=40.,far=4.5):
    """Mean square of the final disturbance. HT = edge over heat, Hr = H^4/(light density), both when the wave crosses the edge.
    Stirring: friction with its noise (etas is stickiness over entropy), and light that comes in lumps of lump times the heat."""
    # keeps: whether the undecayed part keeps the lumps that were taken out of it (else it is smooth, a property of the whole)
    N0=-np.log(ki);zz=lambda N:brentq(lambda x:left(z)-left(x)-N,1e-6,3e3);v0,r0=track(z);h=1e-6
    grid=np.linspace(N0,far,90);J=[]
    for N in grid:
        v,r=track(zz(N));d=lambda f,a:(f(a*(1+h))-f(a*(1-h)))/(2*a*h);J.append((d(lambda a:Q(kind,a,r),v),d(lambda a:Q(kind,v,a),r),-N-.5*np.log((1+z)/(1+zz(N))),r,Q(kind,v,r),np.sqrt((1+z)/(1+zz(N)))))
    J=np.array(J)
    def f(N,c):
        a,b,lk,r,q,H=[np.interp(N,grid,J[:,i]) for i in range(6)];k=np.exp(lk);C=c.reshape(3,3)
        heat=(r/r0)**.25;G=4/3*etas*HT*H/heat*k*k;unit=(k*H)**3*heat*Hr/HT*r0/(2*np.pi**2)          # wave^3 x heat, in units of the first density
        M=np.array([[-a,-b,0],[a+k*0,b-4,-k],[-k,k/3,-4-G]]);s=lump*q*unit;D=np.array([[s*keeps,-s*keeps,0],[-s*keeps,s,0],[0,0,2*G*4/3*r*unit]])
        return (M@C+C@M.T+D).ravel()
    unit0=(ki*np.exp(J[0,2]+N0))**3*Hr/HT*r0/(2*np.pi**2);C0=np.diag([0,4*J[0,3]*unit0,4/3*J[0,3]*unit0]).ravel()
    C=solve_ivp(f,(N0,far),C0,rtol=1e-7,atol=1e-30,method='LSODA').y[:,-1].reshape(3,3)
    ve,re=track(zz(far));x=1e-4*re;gr=(steps(kind,ve,re+x)-steps(kind,ve,re-x))/(2*x);gv=(steps(kind,ve+x,re)-steps(kind,ve-x,re))/(2*x);w=np.array([gv,gr,0]);return float(w@C@w)
def sky(kind,etas,lump,keeps,k=.05,Hi=None,ki=40.):                                                    # Hi (in Planck masses) from the measured strength, or given
    kph=k/3.0857e22*1.97327e-16*GEV;T0=2.7255*8.617333e-14*GEV
    def at(lHi):
        Hi=np.exp(lHi);ri=3*Hi**2;Te=1/(1+Zend);late=np.pi**2/30*g*T0**4*(3.91/g)**(4/3);ae=(late/(2.28971447*ri*Te))**.25
        z=brentq(lambda z:np.log(kph/(Hi/np.sqrt(1+z)))-np.log(ae)+left(z),1e-4,1);H=Hi/np.sqrt(1+z);v,r=track(z);temp=(30*r*ri/(np.pi**2*g))**.25
        return np.log(answer(kind,z,H/temp,H**4/(r*ri),etas,lump,keeps,ki)),z,H,temp/H
    if Hi is None:Hi=np.exp(brentq(lambda x:at(x)[0]-np.log(A),np.log(1e-17),np.log(1e-4),xtol=2e-3))
    return at(np.log(Hi)),Hi
if __name__=='__main__':
    for kind in('made','takes part'):                                                     # start without any light
        z=1/55.;f=lambda N,s:[-Q(kind,s[0],s[1]),-4*s[1]+Q(kind,s[0],s[1])];s=solve_ivp(f,(0,3),[1/(1+z),0.],t_eval=[.25,.5,1,2,3],rtol=1e-10,atol=1e-20)
        print(kind,': start with no light; light / what the history asks for, after 1/4, 1/2, 1, 2, 3 steps',[round(float(b/(((a+b)*Y(a+b)))),3) for a,b in zip(*s.y)])
    out={};kind=sys.argv[1]
    for keeps,ki in((0,10.),(0,40.),(1,10.),(1,40.)):
        try:(_,z,H,TH),Hi=sky(kind,1.,3.8,keeps,ki=ki)
        except ValueError:print(kind,'keeps' if keeps else 'smooth','start at',ki,': no scale gives the measured strength',flush=True);continue
        l=[sky(kind,1.,3.8,keeps,.05*np.exp(d),Hi,ki)[0][0] for d in(-1.,1.)];col=1+(l[1]-l[0])/2;r=2*H**2/np.pi**2/A
        out[f'{"keeps lumps" if keeps else "smooth"}, start at {ki:.0f} H']=dict(steps=float(left(z)),color=float(col),ripples=float(r),heat_over_edge=float(TH));print(kind,'| undecayed part','keeps its lumps' if keeps else 'is smooth','| start at',ki,': steps %.1f, color %.4f, ripples %.1e, heat/H %.0f'%(left(z),col,r,TH),flush=True)
    json.dump(out,open('bath_'+kind.split()[0]+'.json','w'),indent=1)
