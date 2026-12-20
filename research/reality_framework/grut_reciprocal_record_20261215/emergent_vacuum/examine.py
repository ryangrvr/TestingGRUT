"""Inspect the residual defect locations after scoring the six transfer tests."""
from support import *
from transfer import shutil,hashlib
from concurrent.futures import ProcessPoolExecutor
def held_setup(root,row,w):
    w.mkdir(exist_ok=True,parents=True)
    s=row['seed']
    for suffix in ('','.rings','0.txt'):
        name='s'+str(s)+suffix
        shutil.copy(root/name,w/name)
    assert hashlib.sha256((w/f's{s}0.txt').read_bytes()).hexdigest()==row['sha256']
    dump(w/'audit.json',dict(selected={'32768':s}))
    return prep(w,32768)

def defects(g):
    support=set(map(tuple,g.pos))
    dirs=np.r_[np.eye(3,dtype=int),-np.eye(3,dtype=int)]
    missing=Counter();pp=make_table(g)
    openports=[];dist=[]
    for i in np.where(g.deg<6)[0]:
        for j in np.where(pp[i]<0)[0]:
            x=g.pos[i]+(1-2*(j%2))*dirs[j//2]
            if tuple(x) not in support:missing[tuple(x)]+=1
            else:openports.append(g.pos[i])
        dist.append(np.linalg.norm(g.pos[i]))
    holes=[tuple(int(q) for q in k) for k,v in missing.items() if v==6]
    return dict(complete_holes=sorted(holes),closest_deficit=min(dist),
        closest_open_link=float(np.min(np.linalg.norm(openports,axis=1))) if openports else None,
        by_radius=[sum(r<=z for r in dist) for z in (3,5,7,9,11,13,15)],
        unpaired=len(openports),retained=g.C.shape[0]-g.f)
def one(job):
    root,row,w=job
    held_setup(root,row,w)
    y=defects(read(w,32768,'repair'))
    print(row['seed'],str(y)[:350],flush=True)
    return y
if __name__=='__main__':
    w=Path(sys.argv[1]);root=Path(sys.argv[2])
    tests=json.loads((PARENT/'holdout.json').read_text())['32768']['values']
    with ProcessPoolExecutor(4) as pool:
        rows=list(pool.map(one,[(root,r,w/str(r['seed'])) for r in tests]))
    dump(w/'defects.json',{r['seed']:y for r,y in zip(tests,rows)})
