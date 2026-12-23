"""Two sites in open space, solved on a grid and by the simulation. In relative coordinates r (3D) and phi (2D),
H = -2 lam lap_r - (1/I) lap_phi + (I/2) w(r) phi^2 - eps c(r)."""
import json,subprocess,sys
import numpy as np
from pathlib import Path
from scipy.sparse import diags,kron,identity
from scipy.sparse.linalg import eigsh
I=1.7
def grid(lam,eps,hr,hp,Rr,Rp):
    r=(np.arange(int(Rr/hr))+.5)*hr;p=(np.arange(int(Rp/hp))+.5)*hp;x=np.minimum(r/1.8,1);w=6.2*(1-x)**4*(1+4*x)
    y=np.clip((1.8-r)/.6,0,1);c=y**3*(10-15*y+6*y*y)
    def radial(q,h,d):# flux form of -(1/q^(d-1)) d(q^(d-1) d), symmetrized; no flux at 0, zero at the far end
        e=(np.arange(len(q)+1)*h)**(d-1);v=q**(d-1);return diags([(e[:-1]+e[1:])/v/h**2,-e[1:-1]/np.sqrt(v[:-1]*v[1:])/h**2,-e[1:-1]/np.sqrt(v[:-1]*v[1:])/h**2],[0,1,-1])
    H=2*lam*kron(radial(r,hr,3),identity(len(p)))+kron(identity(len(r)),radial(p,hp,2))/I+diags((.5*I*w[:,None]*p[None]**2-eps*c[:,None]).ravel())
    return float(eigsh(H.tocsc(),k=1,sigma=-eps-.5,which='LM')[0][0])
if __name__=='__main__':
    exe=sys.argv[1];out=[]
    for lam,eps in((.1,5),(.3,6)):
        e=[grid(lam,eps,h,2*h,7,9) for h in(.06,.04)];ex=(e[1]*.06**2-e[0]*.04**2)/(.06**2-.04**2)
        o=subprocess.run([exe,'side=2','N=2','n=.6','open=1','start=random','noise=0',f'lam={lam}',f'eps={eps}','kap=2','Rd=.9','A=1.4','Ra=2.2','B=0','tau=.005','walkers=3000','warm=6','blocks=16','seed=5'],capture_output=True,text=True).stdout
        d=np.array([float(l.split()[1]) for l in o.splitlines()])*2;out.append(dict(mobility=lam,binding=eps,grid=ex,grid_steps=e,simulation=d.mean(),error=d.reshape(4,4).mean(1).std(ddof=1)/2));print(out[-1],flush=True)
    if len(sys.argv)>2:Path(sys.argv[2]).write_text(json.dumps(out,indent=1)+'\n')
