"""python after.py   Run after the score. The floor in TEST.md does not cover very small shears, where a network could in principle
rewire in response. Second-order response: rewiring cancels the cost c t^2/2 per site only if its energy scale D is below
2 N var(f') / c, where f' is the slope of the wave energy in the shear at t=0, taken over fully rewired networks."""
from mirror import *
def slope(a):
    L,seed=a;r=np.random.default_rng(seed);g=scramble(L,30*L**3,r);return L,(f(g.P,sh(.05))-f(g.P,sh(-.05)))/.1
def small(a):# the hunt again at smaller shears
    t,seed=a;r=np.random.default_rng(seed);g=scramble(4,192,r);h=lambda:f(g.P,sh(t))-f(g.P,sh(0));c=best=h()
    for k in range(40000):
        T=3e-4*t*(1-k/40000)**2+1e-9;b=r.integers(3);i,j=r.integers(64,size=2)
        if not g.swap(b,i,j):continue
        d=h()
        if d<c or r.random()<np.exp((c-d)/T):c=d;best=min(best,c)
        else:g.swap(b,i,j,False)
    return dict(shear=t,hunted=best,pinned=cost(crystal(4),t))
if __name__=='__main__':
    with ProcessPoolExecutor(4) as p:
        H=p.map(small,[(t,27122900+i) for i,t in enumerate((.02,.05,.1,.25))]);S=list(p.map(slope,[(L,27123000+100*L+k) for L in(6,8) for k in range(60 if L==6 else 24)]));H=list(H)
    out=dict(small_shear=H,response=[])
    for L in(6,8):
        v=np.array([s for l,s in S if l==L]);N=L**3;c=2*cost(scramble(L,30*N,np.random.default_rng(1)).P,.25)/.25**2
        out['response'].append(dict(side=L,networks=len(v),N_var_slope=N*v.var(ddof=1),cost_curvature=c,rewiring_must_cost_less_than=2*N*v.var(ddof=1)/c))
    x=np.exp(sh(1));out['fast_links_cost_at_1']=float((2*x.sum())**.5-6**.5);(here/'after.json').write_text(json.dumps(out,indent=1,default=float)+'\n');print(json.dumps(out,indent=1,default=float))
