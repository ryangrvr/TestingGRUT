import sys,os,io,contextlib;HERE=os.path.dirname(os.path.abspath(__file__));src=open(HERE+'/size_and_turn.py').read().split("rng=np.random.default_rng(1)")[0]
exec(src);rng=np.random.default_rng(77)
for n in(200,500,1200,2400):
    r=[];k=[]
    for t in range(3):
        W=solid(n,rng);L=W[0]
        for ax in range(3):N=wall_cut(*W[:5],ax,rng.random()*L);a=np.array([v for _,v in N]);r.append(np.linalg.norm(a.sum(0))/np.linalg.norm(a,axis=1).sum());k.append(len(N))
    m=np.mean(r);print('places',n,'contacts',round(np.mean(k)),'turn share',round(m,3),'+-',round(np.std(r)/3,3),'held/must',round(h(m)/(pi*m),3),flush=True)
