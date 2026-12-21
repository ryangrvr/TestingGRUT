"""Follow-up with the same addition of a free initial field to each mapped bath."""
from campaign import *
def one(job):
    w,i,k=job;rows=[]
    for j in (128,256):
        name='probe'+k
        run((w,(i,name,j,'free','probe',.1,0,False,k)))
        ref=np.fromfile(w/f'chart{i}/ref').reshape(12,-1)
        q,x,s,y,h,_=load(w/f'{name}{i}_{j}');a,b,c,d,F,_=load(w/f'{k}{i}_{j}')
        norm=np.linalg.norm
        data=(y-d)[:12];target=h[2]*ref
        row=dict(steps=j,cross_energy=h[3]-F[3]-.1,energy=h[3],
                 error=norm(data-target)/norm(data),gain=norm(data)/norm(target),
                 before=norm(data[:3]-target[:3])/norm(data[:3]),
                 after=norm(data[3:]-target[3:])/norm(data[3:]),
                 unresolved12=s[12,1],different_by_12=int(sum((x[12]<1)!=(b[12]<1))),
                 early=s[-1,4],drift=max(abs(s[:,8]))/h[3])
        if j==256:row.update(change=norm(last-data)/norm(data))
        last=data;rows.append(row)
    return dict(index=i,loading=k,runs=rows)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    build(w)
    with ProcessPoolExecutor(4) as pool:
        dump(w/'bath_pulse.json',list(pool.map(one,[(w,i,k) for i in [152,153,158,159,160,161]
                                                      for k in ['bulk','pocket']])))
