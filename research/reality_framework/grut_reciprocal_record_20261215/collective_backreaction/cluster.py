from chart_inputs import *
def build(w):
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off',HERE/'collective.cpp','-o',w/'live'],check=True)
def load(base):
    f=str(base)
    log=Path(f+'.log').read_text().splitlines()
    y=np.fromfile(f+'.y')
    s=np.loadtxt(f+'.txt');q=np.fromfile(f+'.q').reshape(-1,14)
    x=np.fromfile(f+'.x').reshape(len(s),-1)
    assert np.isfinite(q).all() and np.isfinite(s).all() and np.isfinite(y).all()
    return q,x,s,y.reshape(len(s)-1,-1),np.fromstring(log[0],sep=' '),np.fromstring(log[1],sep=' ') if len(log)>1 else None
def job(z):
    w,m,E,seed=z;out={}
    for step in [128,256,512,1024,2048]:
        f=w/f'p{m}_{E}_{seed}_{step}'
        cmd=[w/'live',w/f'chart{m}',f,step,'free','live',E,seed,4,1,'-']
        subprocess.run(list(map(str,cmd)),check=True)
        q,x,s,y,h,r=load(f)
        assert h[0]==0
        # Without coupling a full trip including the lower chamber takes two hand periods.
        T=30/np.sqrt(486);expected=q[:,0]+2*T
        d=dict(early=(q[:,9]>0).astype(int),miss=(q[:,10]>0).astype(int),
               late=((q[:,1]<0)|(q[:,1]>expected+T/36)).astype(int),
               departure=q[:,0],return_time=q[:,1],minimum=q[:,2],peak_B=q[:,3],
               peak_wB=q[:,4],net_work=q[:,5],variation=q[:,6],error=max(abs(s[:,8])),
               inverse=r,waiting=int(s[-1,1]))
        out[str(step)]=d
        if step>=256:
            out["change" if step==256 else f"change{step}"]=np.linalg.norm(y-first)/max(1e-16,np.linalg.norm(y))
        first=y
    return dict(tracks=m,pulse=E,seed=seed,**out)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();build(w)
    with ProcessPoolExecutor(6) as pool:
        z=list(pool.map(job,[(w,m,E,seed) for m in (2,6) for E in (0.,.0001,.001,.01,.1)
                              for seed in (0.,1/64,1/16,.25)]))
    dump(w/'cluster.json',z)
    for k in ('early','miss','late'):
        print(k,sum(x['256'][k][0] for x in z),sum(sum(x['256'][k][1:]) for x in z))
