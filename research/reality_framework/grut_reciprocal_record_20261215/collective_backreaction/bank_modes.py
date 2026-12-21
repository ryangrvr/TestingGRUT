"""Real harmonic realization from equal half-stock modes. Verify every used local layout."""
from chart_inputs import *
from collections import Counter
def local(d,ls):
    N=60-d;chi=6/d*(N/54)**2;m=chi/N
    r=len(ls);assert 3*r<=N
    T=np.zeros((1+r,N))
    for j,h in enumerate(ls):
        b=np.sqrt((9/h-1)/2)
        T[1+j,3*j:3*j+3]=[1,b,-b]
    frac=np.asarray(ls)/9
    masses=np.r_[N-frac.sum(),frac]*m
    T[0]=(np.ones(N)-frac@T[1:])/(N-frac.sum())
    assert min(T[0])>=-1.e-15
    # y=T theta, pi=F^T p, active lift theta=F y, p=T^T pi
    F=T.T*masses/m
    err=lambda x:float(np.max(abs(x)))
    inverse=err(T@F-np.eye(1+r));shift=err(T@np.ones(N)-1.)
    density=err(F.sum(axis=1)-1.)
    energy=err((T@T.T)/m-np.diag(1/masses))
    P=F@T
    orthogonal=max(err(P@P-P),err(P-P.T),err(T@(np.eye(N)-P)))
    return dict(inverse=inverse,shift=shift,density=density,kinetic=energy,spectators=orthogonal)
def check(w,i):
    folder=w/f'chart{i}';n,b,e,S=map(int,(folder/'size').read_text().split())
    deg=np.bincount(np.fromfile(folder/'edges',dtype=np.int32).reshape(-1,3)[:,:2].ravel(),minlength=n)
    ls=np.fromfile(folder/'length',dtype=np.int32)
    host=np.fromfile(folder/'host',dtype=np.int32)
    groups=[[] for _ in range(n)]
    for v,l in zip(host.tolist(),np.repeat(ls,ls-1).tolist()):groups[v].append(l)
    kinds=Counter((int(d),tuple(sorted(h))) for d,h in zip(deg,groups))
    tests=[local(d,h) for d,h in kinds]
    count=Counter(np.repeat(ls,ls-1).tolist())
    assert set(count).issubset({3,5,7,9})
    return dict(index=i,sites=n,patterns=len(kinds),stages=S,
        min_spare=min(60-d-3*len(h) for d,h in kinds),max_stages=max(map(len,groups)),
        cells=int(sum(60-deg)),active=n+S,stages_by_length=[count[k] for k in (3,5,7,9)],
        needs_signed=S-count[9],noninteger_norm=count[5]+count[7],
        max_error={k:max(a[k] for a in tests) for k in tests[0]})
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    dump(w/'bank_modes.json',[check(w,i) for i in range(162,170)])
