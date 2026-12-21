"""Predeclared four-hop test on the discrete inertia charts. Include all-site comparisons."""
from distance import dijkstra,csr_matrix,norm
from campaign import *
def report(w,i):
    folder=w/f'chart{i}'
    n,b,e,M=map(int,(folder/'size').read_text().split())
    a,c,_=np.fromfile(folder/'edges',dtype=np.int32).reshape(-1,3).T
    g=csr_matrix((np.ones(e),(a,c)),shape=(n,n))
    ref=np.fromfile(folder/'ref').reshape(12,n)
    clean=load(w/f'slotslive{i}_256');t=int(clean[4][0])
    r=dijkstra(g,indices=[a[t+b],c[t+b]],directed=False,unweighted=True,min_only=True)
    other=np.arange(e-b)!=t
    def info(d):
        q,x,s,y,h,inv=d;assert int(h[0])==t
        return dict(early=bool(q[t,9]),miss=bool(q[t,10]),returned=q[t,1],absent12=bool(x[12,t]<1),
            turns=int(q[t,9]),others_early=int(sum(q[other,9]>0)),others_miss=int(sum(q[other,10]>0)),
            others_incomplete12=int(sum(x[12,other]<1)),others_incomplete16=int(sum(q[other,13]!=1)),
            witness_changes=int(sum(q[other,11]!=clean[0][other,11])),peak_elsewhere=max(q[other,3]),
            drift=max(abs(s[:,8])),inverse=inv)
    rows=[];timing=True
    for j in (512,1024):
        pair=load(w/f'challenge{i}_{j}');seed=load(w/f'isolated{i}_{j}')
        field=(pair[3]-seed[3])[:12];target=ref*pair[4][2]
        events=[info(pair),info(seed)]
        for z in events:
            timing &= z['early'] and not any(v for k,v in z.items() if k.startswith('others_'))
        def score(m):
            z=dict(n=int(m.sum()),reference=norm(target[:,m])**2/norm(target)**2,
                   error=norm((field-target)[:,m])/norm(field[:,m]),
                   disturbance=norm((field-clean[3][:12])[:,m])/norm(clean[3][:12,m]))
            if j==1024:
                z['change']=norm((field-previous)[:,m])/norm(field[:,m])
                z['pass_wave']=bool(z['reference']>=.90 and z['error']<.10 and z['change']<.01 and z['disturbance']<.01)
            return z
        rows.append(dict(steps=j,pair=events[0],seed=events[1],whole=score(r>=0),far=score(r>=4)))
        previous=field
    return dict(index=i,seed=t,rings=json.loads((w/'return_runs'/str(i)/'result.json').read_text())['rings'],
                rows=rows,timing=timing,passed=bool(timing and rows[-1]['far']['pass_wave']))
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    jobs=[(w,(i,arm,j,'slots','live',E,.25,i==166 and j==512,'-'))
          for j in (512,1024) for i in range(166,170) for arm,E in [('challenge',.1),('isolated',0)]]
    with ProcessPoolExecutor(6) as pool:list(pool.map(run,jobs))
    dump(w/'distant.json',[report(w,i) for i in range(166,170)])
