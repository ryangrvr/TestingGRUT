import sys,os,time,itertools as it
P=os.environ['GRUT_ON_PAPER']# the folder .../grut_reciprocal_record_20261215/on_paper at commit 776f8ab3
sys.path.insert(0,P);A=list(sys.argv);sys.argv=['x','n']
import coexist as cx,stay_light as sl
sys.argv=A
np,sp=cx.np,cx.sp
from scipy.linalg import eigvalsh,eigh
from scipy.sparse.linalg import cg,splu
EVEN=dict(rows=.2623,chance=.2311)
def world(kind,box,seed=1):
    o=cx.World(box,0 if kind=='rows' else seed);box=np.asarray(box,float)
    n=sl.grid([int(x) for x in box],box) if kind=='rows' else sl.Net(np.random.default_rng(seed).random((round(box.prod()),4))*box,box)
    o.kind=kind;o.shift=np.array([p[6] for p in n.P]);o.mid=n.Q.mean(1);assert abs(n.D-o.D).max()<1e-12;return o
def flux(o,a,b,n):# link phases of a uniform field with n units of flux through the plane a,b
    L=o.box;B=2*np.pi*n/(L[a]*L[b]);x=o.mid[o.i];return B*(x[:,a]+o.D[:,a]/2)*o.D[:,b]-B*o.shift[:,a]*L[a]*o.mid[o.j][:,b]
arg=lambda t:(t+np.pi)%(2*np.pi)-np.pi
def relax(o,th):# least action with the same whole numbers about every wall
    f=o.F@th;f0=arg(f);m=np.round((f-f0)/(2*np.pi));x,i=cg(o.M,-(o.F.T@f0),rtol=1e-10,maxiter=20000);assert i==0;return th+x,f0+o.F@x
def c_of(o,f):return float((f**2).sum()/(8*np.pi*EVEN[o.kind]))# action times the strength: S = c/alpha
def index(o,th,rho,full=False):
    H=o.rule(th)-rho*np.diag(o.g5);w=eigvalsh(H,check_finite=False);r=int((w>0).sum()-(w<0).sum())//2;return (r,float(abs(w).min())) if full else r
