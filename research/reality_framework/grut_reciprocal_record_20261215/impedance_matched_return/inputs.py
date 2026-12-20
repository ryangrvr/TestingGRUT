"""Use the actual admitted edges in order. No prospective replacement links."""
import sys,json,math
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from collections import deque,Counter
from concurrent.futures import ProcessPoolExecutor
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'autonomous_emergence'
sys.path.insert(0,str(OLD))
from common import read,depth,dump,D
from stored import gauge
from fronts import bell

def graph(root,i):
    z=root/'return_runs'/str(i)
    d=json.loads((z/'result.json').read_text())
    n=d['n'];g=read(z,n,'repair')
    b=d['reference']['counts'][1]
    edges=np.loadtxt(z/'initial',skiprows=1,usecols=(0,1,2),dtype=int)
    assert np.array_equal(edges,np.c_[g.i,g.j,g.axis]) and g.e==b+d['moving']
    assert len(g.flux)-g.f==d["rings"]
    return g,b,z

def paths(g,b):
    raw=[{} for _ in range(g.n)]
    for j,(u,v) in enumerate(zip(g.i[:b].tolist(),g.j[:b].tolist())):
        raw[u][v]=j+1;raw[v][u]=-j-1
    def shortest(s,t):
        parent={s:None};q=deque([s])
        while q:
            u=q.popleft()
            for v in raw[u]:
                if v in parent:continue
                parent[v]=u
                if v==t:
                    line=[]
                    while v!=s:
                        u=parent[v];line.append(raw[u][v]);v=u
                    return line[::-1]
                q.append(v)
        raise RuntimeError('disconnected raw chart')
    for u,v in zip(g.i[b:].tolist(),g.j[b:].tolist()):
        routes=[[a,raw[x][y],-c] for x,a in raw[u].items() for y,c in raw[v].items() if y in raw[x]]
        assert len(routes)<=4
        if not routes:
            h=shortest(u,v);assert len(h)>3
            routes=[h]
        yield routes

def prepare(job):
    root,out,i=job;g,b,z=graph(root,i)
    routes=list(paths(g,b));deg=depth(g.i,g.j,g.n)
    count=np.array([len(p) if len(p[0])==3 else 0 for p in routes])
    owner=np.repeat(np.arange(len(routes)),[len(p) for p in routes])
    allpaths=[q for lines in routes for q in lines];l=np.array(list(map(len,allpaths)))
    j=np.repeat(np.arange(len(allpaths)),l);idx=np.concatenate(allpaths)
    P=sp.csr_matrix((np.sign(idx),(abs(idx)-1,j)),shape=(b,len(l)))
    assert (g.G[:b].T@P-g.G[b:][owner].T).nnz==0
    with (out/f'paths{i}').open('w') as f:
        print(b,g.e,g.n,len(allpaths),file=f)
        for col,p in zip(owner,allpaths):
            print(b+col,len(p),*p,file=f)
    np.savetxt(out/f'bell{i}',bell(g.pos))
    np.savetxt(out/f'depth{i}',deg,fmt='%d')
    deep=np.minimum(deg[g.i[b:]],deg[g.j[b:]])>=21
    data=dict(index=i,n=g.n,raw=b,added=len(routes),paths=len(allpaths),
              route_hist=np.bincount(count,minlength=5),lengths=dict(sorted(Counter(l.tolist()).items())),
              shared_max=int(max(abs(P)@np.ones(len(l)))),aux_sites=int(sum(l)-len(l)),
              deep=int(deep.sum()),deep_missing=int((deep&(count==0)).sum()),
              deep_sites=int((deg>=21).sum()),max_length=max(l))
    print(data,flush=True);return data

if __name__=='__main__':
    root,w=map(Path,sys.argv[1:]);w.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(4) as pool:dump(w/'paths.json',list(pool.map(prepare,[(root,w,i) for i in range(150,154)])))

def comparison(g):
    if len(g.flux)==g.f:return gauge(g)[0]
    # Preserve extra loops in evolution. Only squares carry source and readout.
    from scan import vacuum
    from transfer import step
    V=vacuum(g);C=g.C[:g.f].tocsr()
    E=C.T@(np.eye(3)[g.normal]*bell(g.pos)[g.base,None]);v=0*E
    ans=[]
    for t in range(1,13):
        for _ in range(2):E,v=step(V,E,v,.5)
        ans.append(.5*np.bincount(g.base,(C@E)[np.arange(g.f),g.normal],minlength=g.n))
    return np.array(ans)
