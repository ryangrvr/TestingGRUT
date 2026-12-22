"""All three-leg pilots at once, each with its full spin space. Independent of the solver.

Position is the variable on the ramp. Every pilot then meets the same coupling at the same step,
so one diagonalization serves all of them, and only the time spent in the step differs. Energy is
exact by construction. No tables, no truncation beyond 121 even states, no common code beyond the
matrices themselves. Neighbours and heat are left out: three-leg paths rarely meet the first.
"""
import numpy as np
from spins import matrices,SPACE
UP,TOOTH=37/6,1/6
off=lambda p:abs((p/(2*np.pi)+.5)%1-.5)
class Batch:
    def __init__(self,s,steps):
        self.K,self.B=matrices(s,3,*SPACE[3]);self.n=2*s;self.dx=1/steps
        x=(np.arange(steps)+.5)/steps;A=lambda x:.5625+.4375*np.cos(.5*np.pi*(np.sqrt(1+8*x)-1))
        self.W=np.r_[1.,A(x),.125]          # foot, midpoints, top
        K,B=self.K.toarray(),self.B.toarray()
        self.E,self.V=np.linalg.eigh(K[None]+self.W[:,None,None]*B)
        self.ref=self.E[-1,0];self.ref_state=self.V[-1][:,0]
    def hold(self,z,k,dt):
        """Exact evolution at fixed position. z has real and imaginary parts side by side."""
        V=self.V[k];m=z.shape[1]//2;c=V.T@z;a=np.outer(self.E[k]-self.ref,dt);C,S=np.cos(a),np.sin(a)
        return V@np.hstack([c[:,:m]*C+c[:,m:]*S,c[:,m:]*C-c[:,:m]*S])
    def ramp(self,z,v,inv,up):
        path=range(1,len(self.W)-1) if up else range(len(self.W)-2,0,-1);last=0 if up else len(self.W)-1;t=np.zeros(len(v))
        def jump(z,v,k,last):
            b=(z*(self.B@z)).sum(0);b=(b[:len(v)]+b[len(v):])/self.n
            return np.sqrt(v*v-2*inv*(self.W[k]-self.W[last])*b)
        for k in path:
            v=jump(z,v,k,last);new=np.sqrt(v*v+(1 if up else -1)*inv*self.dx)
            dt=2*self.dx/(v+new);z=self.hold(z,k,dt);t+=dt;v=new;last=k
        return z,jump(z,v,len(self.W)-1 if up else 0,last),t
def pass_(v,phi,J,I,inv,kappa,L,l,grid=24):
    """One excursion of unfolded length L, teeth of length l at each end. Fourth order in position."""
    if not kappa:return v,phi+J/I*L/v,J,L/v
    def f(z,y):
        b=np.pi*z/l;return np.array([-inv*kappa*np.pi/l*np.sin(2*b)*np.cos(18*y[1])/y[0],y[2]/I/y[0],18*kappa*np.sin(b)**2*np.sin(18*y[1])/y[0],1/y[0]])
    y=np.array([v,phi,J,0*v]);h=l/grid;single=L<l*1.000001
    for end in range(1 if single else 2):
        for i in range(grid):
            z=i*h;a=f(z,y);b=f(z+h/2,y+h/2*a);c=f(z+h/2,y+h/2*b);d=f(z+h,y+h*c);y=y+h/6*(a+2*b+2*c+d)
        if not single and not end:g=(L-2*l)/y[0];y[3]+=g;y[1]+=y[2]/I*g
    return y
def run(core,s,kappa,length,wide,E0,tmax,steps=192):
    """E0 is each pilot's initial hand energy. Pilots are dropped at their first missed return."""
    A,_,origin,out=np.fromfile(core/'times').reshape(-1,4).T;legs=np.fromfile(core/'length',np.int32)
    ids=np.flatnonzero(legs==3);A,origin,out=A[ids],origin[ids],out[ids];E0=np.asarray(E0)[ids];m=len(ids)
    q=Batch(s,steps);inv=108/A**2;T=6*A/np.sqrt(486);om=2*np.pi/T;I=2*E0/om**2;J=I*om
    t=np.zeros(m);v=np.sqrt(486)/(2*A);z=np.hstack([np.repeat(q.V[-1][:,:1],m,1),np.zeros((len(q.ref_state),m))])
    first=np.full(m,-1.);tripno=np.full(m,-1);trips=np.zeros(m,int)
    # Seated pilots start their first wait at the contact before departure, with the hand unmoved.
    phi=om*(out-origin);t=out.copy()
    def bounce(live,L,l,half,shift):
        nonlocal v,phi,J,t
        start=t.copy();todo=live.copy()
        while todo.any():
            i=np.flatnonzero(todo);a=pass_(v[i],phi[i],J[i],I[i],inv[i],kappa,L,l)
            v[i],phi[i],J[i]=a[0],a[1],a[2];t[i]+=a[3];todo[i]=(off(phi[i]+shift)>=half)&(t[i]<=tmax)
        return t-start
    live=np.ones(m,bool)
    while live.any():
        i=np.flatnonzero(live);z[:,np.r_[i,i+m]],v[i],d=q.ramp(z[:,np.r_[i,i+m]],v[i],inv[i],False);t[i]+=d;phi[i]+=J[i]/I[i]*d
        live&=t<=tmax;inside=live&(off(phi+np.pi)<1/36+wide)
        if inside.any():
            d=bounce(inside,length,length,1/36+wide,np.pi);i=np.flatnonzero(inside);z[:,np.r_[i,i+m]]=q.hold(z[:,np.r_[i,i+m]],0,d[i]);live&=t<=tmax
        i=np.flatnonzero(live)
        if not len(i):break
        z[:,np.r_[i,i+m]],v[i],d=q.ramp(z[:,np.r_[i,i+m]],v[i],inv[i],True);t[i]+=d;phi[i]+=J[i]/I[i]*d
        live&=t<=tmax;ok=live&(off(phi)<1/36);bad=live&~ok&(first<0);first[bad]=t[bad];tripno[bad]=trips[bad];live&=~bad
        trips[ok]+=1
        if ok.any():
            d=bounce(ok,UP,TOOTH,1/36,0.);i=np.flatnonzero(ok);z[:,np.r_[i,i+m]]=q.hold(z[:,np.r_[i,i+m]],-1,d[i]);live&=t<=tmax
    return dict(ids=ids,first=first,tripno=tripno,trips=trips,norm=float(abs((z*z).sum(0).reshape(2,m).sum(0)-1).max()))
