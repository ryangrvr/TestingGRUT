"""Does the floor act on long waves too, and not only on an exactly uniform shear? Run after the score, not gated.

A shear t cos(Kz) in the x-y plane replaces the uniform one. The tensor waves' leading operator on it is solved exactly on
a lattice of side L and the zero-point energy is differentiated twice in t. Terms with derivatives of the background are left
out. They are of order K^2 and change the wave's speed, not its value at K = 0."""
import numpy as np,json,sys
from shear import curvature
def slow(L,m,h=.02):
    z=np.arange(L);c=np.cos(2*np.pi*m*z/L);d=4*np.sin(np.pi*np.arange(L)/L)**2
    D=2*np.eye(L)-np.eye(L,k=1)-np.eye(L,k=-1);D[0,-1]-=1;D[-1,0]-=1
    x,y=np.meshgrid(d,d,indexing='ij');x,y=x.ravel(),y.ravel();keep=x+y>0;x,y=x[keep],y[keep]
    def E(t):
        V=np.exp(-t*c/2**.5)[None]*x[:,None]+np.exp(t*c/2**.5)[None]*y[:,None]
        A=np.broadcast_to(D,(len(x),L,L)).copy();A[:,z,z]+=V;return np.sqrt(np.linalg.eigvalsh(A)).sum()/L**3
    return (E(h)-2*E(0)+E(-h))/h**2
if __name__=='__main__':
    out={}
    for L in(8,16,24):
        # the average of cos^2 is one half, so 2 slow -> curvature as K -> 0. m=0 is the uniform shear itself.
        out[L]=dict(uniform=slow(L,0)/curvature(L),longest=2*slow(L,1)/curvature(L));print(L,out[L],flush=True)
    if len(sys.argv)>1:open(sys.argv[1],'w').write(json.dumps({'ratio_to_uniform_floor':out},indent=1)+'\n')
