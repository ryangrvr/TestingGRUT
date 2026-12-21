"""Consecutive growth, repair, discrete inertia allocation and closed return tests."""
from campaign import *
from return_inputs import job as form
import shutil
def inputs(args):
    w,i=args;z=w/'return_runs'
    form((z,i))
    d=json.loads((z/str(i)/'result.json').read_text())
    row=dict(index=i,growth=d)
    if not d['ready']:return row
    row['chart']=actual((w,w,i))
    folder=w/f'chart{i}';n,b,e,M=map(int,(folder/'size').read_text().split())
    l=np.fromfile(folder/'length',dtype=np.int32)
    host=np.fromfile(folder/'host',dtype=np.int32)
    edges=np.fromfile(folder/'edges',dtype=np.int32).reshape(-1,3)
    d0=np.bincount(edges[:,:2].ravel(),minlength=n)
    load=np.bincount(host,np.repeat(l,l-1),minlength=n).astype(int)
    shares=9*(60-d0)
    unit=(6/d0*((60-d0)/54)**2)/shares
    speed=np.sqrt(1/(486*unit[host]))
    row.update(solvent=bool(np.all(load<shares)),debit=int(sum(load)),before=int(sum(shares)),
               after=int(sum(shares-load)),max_load=max(load),packed=int(sum((load+17)//18)),
               min_balance=int(min(shares-load)),max_speed=max(speed),min_speed=min(speed))
    return row
def simulate(args):
    w,i,step,mode=args
    run((w,(i,'slots'+mode,step,'slots',mode,.1,0,step==256 and mode=='live','-')))
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    z=w/'return_runs';z.mkdir(exist_ok=True)
    build(w)
    (z/'build').mkdir(exist_ok=True)
    for name in ['reference','priced']:shutil.copy(w/'mature'/name,z/'build'/name)
    with ProcessPoolExecutor(5) as pool:
        rows=list(pool.map(inputs,[(w,i) for i in range(162,170)]))
        dump(w/'capacity_inputs.json',rows)
        jobs=[(w,d['index'],step,mode) for step in (128,256) for d in rows if d.get('solvent')
              for mode in ('live','fixed')]
        list(pool.map(simulate,jobs))
