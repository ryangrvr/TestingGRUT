"""Post-score diagnostic. Match initial seed displacement and separate local from distant signal."""
from campaign import *
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
norm=np.linalg.norm
def job(z):
    w,i=z;folder=w/f'chart{i}';out=[]
    n,b,e,M=map(int,(folder/'size').read_text().split())
    a,c,_=np.fromfile(folder/'edges',dtype=np.int32).reshape(-1,3).T
    g=csr_matrix((np.ones(e),(a,c)),shape=(n,n))
    ref=np.fromfile(folder/'ref').reshape(12,n)
    for j in (512,1024):
        q,x,t,y,h,_=load(w/f'pair{i}_{j}');s=int(h[0])+b
        # Three legs. The unforced phase profile contributes (3/8) sin(pi/3)^2 A^2.
        assert np.fromfile(folder/'length',dtype=np.int32)[s-b]==3
        deposit=(3/8)*.75*h[1]**2
        run((w,(i,'same',j,'free','live',0,deposit,False,'-')))
        z,_,_,d,meta,_=load(w/f'same{i}_{j}')
        assert abs(meta[1]-h[1])<=1e-14
        r=dijkstra(g,indices=[a[s],c[s]],directed=False,unweighted=True,min_only=True)
        row=dict(index=i,steps=j,seed_alone_energy=deposit,amplitude_difference=meta[1]-h[1],
            alone_return=z[s-b,1],both_return=q[s-b,1],signals=[])
        current=[(y-load(w/f'seed{i}_{j}')[3])[:12],(y-d)[:12]]
        for k,f in enumerate(current):
            target=h[2]*ref
            for radius in (0,1,2,4,8):
                m=r>=radius
                score=dict(match=['energy','amplitude'][k],minimum_distance=radius,
                     count=int(sum(m)),target_share=norm(target[:,m])**2/norm(target)**2,
                     error=norm(f[:,m]-target[:,m])/norm(f[:,m]),
                     gain=norm(f[:,m])/norm(target[:,m]))
                if j>512:score['change']=norm((f-previous[k])[:,m])/norm(f[:,m])
                row['signals'].append(score)
        previous=current;out.append(row)
    return out
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    with ProcessPoolExecutor(4) as pool:
        dump(w/'distance.json',list(pool.map(job,[(w,i) for i in base])))
