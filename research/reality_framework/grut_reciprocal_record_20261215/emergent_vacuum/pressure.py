"""Fixed-geometry comparison. A constrained negative direction suffices."""
from support import *
from scipy.sparse.linalg import LinearOperator
from stability import certify,predict
from ordered import ordered
from calibrate import acquire
from scipy.optimize import brentq

def witness(t):
    # Eliminate diagonal number curvature, with the conserved uniform mode removed.
    # Put magnetic variation to zero first. A negative test already suffices.
    g=t.g;root=math.sqrt(t.nu);R=t.H/t.nu;J=t.J/root
    iq=2/g.deg
    def project(x):return iq*(x-iq@x/sum_i)
    sum_i=iq.sum()
    def apply(r):return R@r-J@project(J.T@r)
    z,v=eigsh(LinearOperator((g.n,)*2,matvec=apply,dtype=float),k=1,
              which='SA',tol=1e-9,v0=np.cos(np.arange(g.n)*.123))
    r=v[:,0]
    assert np.linalg.norm(apply(r)-z[0]*r)<1e-7
    q=-project(J.T@r);norm=r@r+q@q
    delete=(r@(R@r)+2*r@(J@q)+.5*g.deg@(q*q))/norm
    grad=q@(t.Q@q-.5*g.deg*q)/norm
    assert abs(q.sum())<1e-8 and abs(delete-z[0]/norm)<1e-7
    return dict(no_gradient=delete,gradient=grad,restored=delete+grad,
                net_number=q.sum(),participating_sites=(q@q)**2/(q**4).sum(),
                k_rms=np.sqrt(q@(g.L@q)/(q@q)),max_site=int(np.argmax(abs(q))))

def run(w):
    report={};n=32768
    supp=json.loads((w/'supports.json').read_text())[str(n)]
    seeds=json.loads((PARENT/'calibration.json').read_text())
    B0=seeds[str(n)]['static']['b'];a=8.
    for arm in ['raw','repair']:
        g=read(w,n,arm)
        c=acquire(g);b=c['static']['b'];k0=supp[arm]['gap']
        cont=predict(c,a);kc=cont['kJ']
        cases={}
        for x in sorted(set([b,B0])):
            t=g.tangent(NU/a**3,x/a**2)
            row=dict(field=x,periodic=ordered(a,NU,x),drop=witness(t))
            print(arm,row,flush=True)
            try:row['certificate']=certify(t)
            except AssertionError:row['certificate']=None
            cases['parent_field' if x==B0 else 'own_field']=row
        report[arm]=dict(calibrated_b=b,calibrated_kJ=kc,scalar_gap=k0,
              gap_ratio=kc/k0,nominal_box_ratio=kc*32/math.pi,
              extent_ratios=kc*np.ptp(g.pos,axis=0)/math.pi,cases=cases)
    dump(w/'pressure.json',report)
if __name__=='__main__':run(Path(sys.argv[1]))
