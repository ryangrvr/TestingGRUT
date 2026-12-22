"""After the score. Recheck single pilots with an adaptive integrator, and the ledger from the files.

Shares only the spin matrices with batch.py. Tolerances replace fixed steps on ramps and teeth.
"""
from setup import *
from concurrent.futures import ProcessPoolExecutor
from scipy.integrate import solve_ivp
from spins import matrices,SPACE
UP,TOOTH=37/6,1/6
off=lambda p:abs((p/(2*np.pi)+.5)%1-.5)
def spin(s,keep={}):
    if s not in keep:
        K,B=(q.toarray() for q in matrices(s,3,*SPACE[3]));keep[s]=(K,B,np.linalg.eigh(K+.125*B),np.linalg.eigh(K+B))
    return keep[s]
def follow(job):
    """First missed return and the trips before it, or None by tmax."""
    s,a,origin,out,E0,kappa,length,wide,tmax=job
    K,B,(e1,V1),(e2,V2)=spin(s);n=2*s;N=len(e1);inv=108/a**2;om=2*np.pi*np.sqrt(486)/(6*a);I=2*E0/om**2;J=I*om;ref=e1[0]
    psi=V1[:,0].astype(complex);t=float(out);v=np.sqrt(486)/(2*a);phi=om*(out-origin);trips=0
    def ramp(psi,v,sgn):
        def f(q,y):
            x=1-q if sgn<0 else q;z=y[:N]+1j*y[N:2*N];w=y[2*N];c=np.sqrt(1+8*x);A=.5*np.pi*(c-1)
            Bz=B@z;d=-1j*(K@z-ref*z+(.5625+.4375*np.cos(A))*Bz)/w
            return np.r_[d.real,d.imag,inv*sgn*(.5+.875*np.pi*np.sin(A)/c*np.vdot(z,Bz).real/n)/w,1/w]
        y=solve_ivp(f,(0,1),np.r_[psi.real,psi.imag,v,0.],method='DOP853',rtol=1e-9,atol=1e-11).y[:,-1]
        return y[:N]+1j*y[N:2*N],y[2*N],y[-1]
    def excursion(v,phi,J,L,l):
        if not kappa:return v,phi+J/I*L/v,J,L/v
        def f(z,y):
            b=np.pi*z/l;return [-inv*kappa*np.pi/l*np.sin(2*b)*np.cos(18*y[1])/y[0],y[2]/I/y[0],18*kappa*np.sin(b)**2*np.sin(18*y[1])/y[0],1/y[0]]
        y=[v,phi,J,0.]
        for end in range(1 if l==L else 2):
            y=solve_ivp(f,(0,l),y,method='DOP853',rtol=1e-11,atol=1e-14).y[:,-1]
            if l<L and not end:g=(L-2*l)/y[0];y[1]+=y[2]/I*g;y[3]+=g
        return y
    def wait(v,phi,J,t,L,l,half,shift):
        start=t
        while True:
            v,phi,J,d=excursion(v,phi,J,L,l);t+=d
            if off(phi+shift)<half or t>tmax:return v,phi,J,t,t-start
    while True:
        psi,v,d=ramp(psi,v,-1);t+=d;phi+=J/I*d
        if t>tmax:return None
        if off(phi+np.pi)<1/36+wide:
            v,phi,J,t,d=wait(v,phi,J,t,length,length,1/36+wide,np.pi)
            if t>tmax:return None
            psi=V2@(np.exp(-1j*(e2-ref)*d)*(V2.T@psi))
        psi,v,d=ramp(psi,v,1);t+=d;phi+=J/I*d
        if t>tmax:return None
        if off(phi)>=1/36:return t,trips
        trips+=1;v,phi,J,t,d=wait(v,phi,J,t,UP,TOOTH,1/36,0.)
        if t>tmax:return None
        psi=V1@(np.exp(-1j*(e1-ref)*d)*(V1.T@psi))
def compare(w,pool,i,arm,tmax=END,size=16,seed=5):
    """Half of the sample missed a gate according to batch.py, half did not."""
    q=np.load(w/'out'/f'{arm}{i}.npz');A,_,origin,out=np.fromfile(core(w,i)/'times').reshape(-1,4).T
    matched,at,kappa,share=ARMS[arm];h=hand(w,i,share);rng=np.random.default_rng(seed)
    late=np.flatnonzero(q['first']>=0);fine=np.flatnonzero(q['first']<0);ids=np.sort(np.r_[rng.permutation(late)[:size//2],rng.permutation(fine)[:size-size//2]])
    r=list(pool.map(follow,[(8192,A[e],origin[e],out[e],h[e],kappa,*parts(w,at,matched)[3],tmax) for e in q['ids'][ids]]))
    same=[(z is None and q['first'][k]<0) or (z is not None and z[1]==q['tripno'][k] and abs(z[0]-q['first'][k])<.05) for k,z in zip(ids,r)]
    return dict(chart=i,arm=arm,pilots=size,agree=int(sum(same)),differ=[dict(pilot=int(q['ids'][k]),batch=[float(q['first'][k]),int(q['tripno'][k])],adaptive=z) for k,z,s in zip(ids,r,same) if not s])
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();rows=[]
    with ProcessPoolExecutor(4) as pool:
        for arm in(sys.argv[2:] or ('original','matched','teeth','reversed')):rows.append(compare(w,pool,FULL[0],arm));print(rows[-1],flush=True)
    dump(here/'verify.json',rows)
