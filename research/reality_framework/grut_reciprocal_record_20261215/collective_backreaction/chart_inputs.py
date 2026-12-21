"""Read the parent admitted charts and bind each private stage to a raw host."""
from pathlib import Path
import sys,json,subprocess
import numpy as np
from concurrent.futures import ProcessPoolExecutor
HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'impedance_matched_return'
sys.path.insert(0,str(BASE))
from inputs import graph,paths,depth,dump
from fronts import bell
from band import quadrature

def write(w,i,pos,edges,b,lines,names):
    z=w/f'chart{i}';z.mkdir(exist_ok=True)
    n=len(pos);E=len(edges)
    seen=[];hosts=[]
    for j,line in enumerate(lines):
        seen.append(len(line))
        p=edges[b+j,0]
        for tok in line:
            r=edges[abs(tok)-1,:2]
            assert (r[0] if tok>0 else r[1])==p and abs(tok)<=b
            p=r[1] if tok>0 else r[0]
            hosts.append(p)
        assert p==edges[b+j,1]
        hosts.pop()
    assert max(seen)<=9
    for k,x in [('points',pos),('edges',edges),('length',seen),('host',hosts)]:
        np.array(x,dtype=np.int32).tofile(z/k)
    np.array(bell(pos),dtype='float64').tofile(z/'bell')
    (z/'size').write_text(f'{n} {b} {E} {len(hosts)}\n')
    np.array(names,dtype=np.float64).tofile(z/'times')
    return dict(index=i,n=n,raw=b,pilots=E-b,stages=len(hosts),maxhost=np.bincount(hosts).max(),
                lengths=np.bincount(seen).tolist())

def cluster(w,m):
    L=16;pos=np.indices((L,L,L)).reshape(3,-1).T-8
    v,a=np.where(pos<7);steps=np.array([L*L,L,1])
    edges=np.c_[v,v+steps[a],a]
    sites=[(0,0),(1,0),(-1,0),(0,1),(1,1),(-1,1)][:m]
    ids=[np.flatnonzero((pos[v,0]==0)&(pos[v,1]==j)&(pos[v,2]==k)&(a==0))[0] for j,k in sites]
    edges=np.vstack((np.delete(edges,ids,axis=0),edges[ids]))
    from types import SimpleNamespace
    g=SimpleNamespace(n=L**3,i=edges[:,0],j=edges[:,1])
    b=len(edges)-m;lines=[r[0] for r in paths(g,b)];assert all(len(q)==3 for q in lines)
    u=np.arange(m)*.012+.03
    return write(w,m,pos,edges,b,lines,np.c_[np.full(m,5),u,u,u])

def actual(job):
    v,w,i=job;g,b,z=graph(v,i)
    edges=np.c_[g.i,g.j,g.axis]
    times=np.frombuffer(subprocess.check_output([w/'schedule',z/'initial']),dtype=np.float64).reshape(-1,4)
    assert times.shape==(g.e-b,4) and min(times[:,3])>3.375
    r=write(w,i,g.pos,edges,b,[a[0] for a in paths(g,b)],times)
    d=w/f'chart{i}'
    quadrature(g,5,lead=5).tofile(d/'ref')
    r.update(old_pass=json.loads((z/'result.json').read_text())['old_pass'],first=float(min(times[:,3])))
    print(r,flush=True)
    return r
if __name__=='__main__':
    v,w=map(lambda x:Path(x).resolve(),sys.argv[1:]);w.mkdir(exist_ok=True,parents=True)
    subprocess.run(['g++','-O3','-std=c++17',HERE/'schedule.cpp','-o',w/'schedule'],check=True)
    out=[cluster(w,m) for m in [2,6]]
    with ProcessPoolExecutor(4) as pool:
        out+=list(pool.map(actual,[(v,w,i) for i in (152,153,158,159,160,161)]))
    dump(w/'charts.json',out)
