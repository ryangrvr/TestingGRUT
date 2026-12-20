"""Enforce fixed total number before judging the remaining same-load comparison."""
from support import *
from bound import lower
from scipy.sparse.linalg import splu

def check(w):
    g=read(w,32768,'repair')
    b=json.loads((w/'pressure.json').read_text())['raw']['calibrated_b']
    t=g.tangent(NU/512,b/64)
    root=math.sqrt(t.nu)
    H=sp.bmat([[lower(t)/t.nu,t.J/root],[t.J.T/root,t.Q]],format='csc')
    H=((H+H.T)*.5-1.e-5*sp.eye(H.shape[0],format='csc')).tocsc()
    F=splu(H,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,
           options={'SymmetricMode':True,'Equil':False})
    assert np.array_equal(F.perm_r,F.perm_c)
    d=F.U.diagonal()
    e=np.r_[np.zeros(g.n),np.ones(g.n)/np.sqrt(g.n)]
    test=np.sin(.23*np.arange(len(e)))
    x=F.solve(e)
    err=max(max(abs(H@x-e)),max(abs(H@F.solve(test)-test)))
    assert err<1e-8 and min(abs(d))>1e-8 and abs(e@x)>1e-8
    # span(H^-1 e) is H-orthogonal to ker(e^T). Sylvester inertia applies.
    neg=int(np.sum(d<0));negative_in_subspace=neg-int(e@x<0.)
    result=dict(negative_pivots=neg,min_abs_pivot=min(abs(d)),shift=1.e-5,solve_inf=err,
        compliance=e@x,constrained_negative=negative_in_subspace,
        certified=negative_in_subspace==0)
    print(result,flush=True)
    dump(w/'constraint.json',result)

if __name__=='__main__':check(Path(sys.argv[1]))
