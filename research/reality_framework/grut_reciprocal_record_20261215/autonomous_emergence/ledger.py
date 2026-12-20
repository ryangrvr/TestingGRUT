"""Charge every admission. Keep the earlier topology separate from the financing decision."""
from common import *
from concurrent.futures import ProcessPoolExecutor

def costs(g,before):
    # A table of degrees around each end immediately BEFORE its change.
    deg=np.zeros(g.n,int);adj=np.full((g.n,6),-1,int)
    history=np.zeros((g.e,2,7),np.int8)
    for s,(u,v) in enumerate(zip(g.i,g.j)):
        for h,(i,j) in enumerate(((u,v),(v,u))):
            d=deg[i];history[s,h,0]=d
            if d:history[s,h,1:d+1]=deg[adj[i,:d]]
            adj[i,d]=j
        deg[u]+=1;deg[v]+=1
    assert np.array_equal(deg,g.deg)
    a,b=history[:,:,0].astype(int).T
    out={}
    for pay in (.5,1.):
        results=[]
        for Q in range(1,55):
            q=Q-pay*deg;mn=q.min()
            row=dict(Q=Q,minimum=mn,eligible=bool(mn>=1))
            if mn<0:
                results.append(row);continue
            table=Q-pay*np.arange(7)
            W=h0(table[:,None],table[None,:])
            delta=W[a+1,b+1]
            # A zero neighbor degree marks an empty slot.
            for u,d in enumerate([a,b]):
                for s in range(1,7):
                    nb=history[:,u,s]
                    delta=delta+(nb!=0)*(W[d+1,nb]-W[d,nb])
            assert abs(delta.sum()-h0(q[g.i],q[g.j]).sum())<1.e-8
            assert q.sum()+2*pay*g.e==Q*g.n
            row.update(minimum=mn,mean=q.mean(),max_growth=delta[:before].max(),
                max_repair=delta[before:].max(),zero_gap_admissions=int(np.sum(delta<=0)),
                isolated_first=delta[0],repair_total=delta[before:].sum(),formation_total=delta[:before].sum(),
                max_per_bond=delta.max(),one_gap_solvent=bool(delta.max()<=1. and mn>=1),
                all_surplus=g.e-delta.sum(),stock_residual=q.sum()+2*pay*g.e-Q*g.n)
            results.append(row)
        out[str(pay)]=results
    return out

def pivot(g,b,mode):
    # The permanently protected birth tree keeps a message route throughout.
    n=g.n;i=g.i.tolist();j=g.j.tolist();a=g.axis.tolist()
    p=[[-1]*6 for v in range(n)]
    prev=[-1]*n;dist=[0]*n
    born={0};tree=set()
    ident={}
    for e in range(b):
        u,v=i[e],j[e];d=2*a[e]
        if u not in born or v not in born:
            x,y=(v,u) if u in born else (u,v)
            assert y in born and x not in born
            prev[x]=y;dist[x]=dist[y]+1;born.add(x);tree.add(e)
        p[u][d]=v;p[v][d+1]=u
        ident[u,v]=ident[v,u]=e
    assert len(tree)==n-1
    def paths(u,d,v):
        for r in range(6):
            if r//2==d//2:continue
            l=p[u][r];w=p[v][r]
            if l>=0 and w>=0 and p[l][d]==w:yield (ident[u,l],ident[l,w],ident[w,v])
    def blank(e):return next(paths(i[e],2*a[e],j[e]),None) is None
    bare=[e for e in range(b) if blank(e)]
    usable=set(bare)-tree
    initial=len(usable);order=sorted(usable)
    q=30-.5*np.bincount(np.r_[g.i[:b],g.j[:b]],minlength=n)
    cost=h0(q[g.i],q[g.j])
    travel=0;move=0;work=0.;visited=0
    live=np.zeros(g.e,bool);live[:b]=1
    def distance(x,y):
        t=0
        while x!=y:
            if dist[x]<dist[y]:x,y=y,x
            x=prev[x];t+=1
        return t
    # Receivers sorted by earliest of the two discovery IDs in each original round.
    order_e=sorted(range(b,g.e),key=lambda e:min(i[e],j[e]))
    for step in range(8):
        prior=move
        for e in order_e:
            if live[e]:continue
            u,v=i[e],j[e];d=2*a[e]
            path=next(paths(u,d,v),None)
            if path is None:continue
            chosen=None
            if mode=='local':
                options=sorted({ident[x,y] for x in (u,v) for y in p[x] if y>=0})
                chosen=next((z for z in options if z in usable and z not in path and blank(z)),None)
            else:
                while order and not blank(order[-1]):
                    usable.remove(order.pop())
                if order and order[-1] not in path:chosen=order.pop()
            if chosen is None:continue
            k=chosen;x,y=i[k],j[k]
            # An unoccupied donor is carried along the protected tree, allowing old slots to clear.
            assert k not in tree and live[k] and blank(k) and k not in path
            assert cost[e]<=1.
            travel+=min(distance(x,u)+distance(y,v),distance(x,v)+distance(y,u))
            usable.remove(k);live[k]=False
            p[x][2*a[k]]=p[y][2*a[k]+1]=-1
            assert p[u][d]==p[v][d+1]==-1 and next(paths(u,d,v),None) is not None
            p[u][d]=v;p[v][d+1]=u;ident[u,v]=ident[v,u]=e
            live[e]=True;move+=1;work+=cost[e]-cost[k]
        if move==prior:break
    assert live.sum()==b and abs(cost[live].sum()-cost[:b].sum()-work)<1e-7
    # Net work is paid from a carried per-link unit less the original hopping cost.
    return dict(non_square=len(bare),spanning_tree_surplus=initial,moves=move,
              missing_demand=g.e-b-move,number_defect=q.sum()+live.sum()-30*n,
              hops=travel,net_work=work,final=stats(g.i[live],g.j[live],n))

def run(job):
    root,w,idx=job
    g,d,b=load(root,idx)
    z=depth(g.i,g.j,g.n)
    raw=stats(g.i[:b],g.j[:b],g.n)
    data=dict(index=idx,n=g.n,raw=raw,full=stats(g.i,g.j,g.n),costs=costs(g,b))
    for k in ('local','route'):data[k]=pivot(g,b,k)
    # Numeric file consumed by the split Hamiltonian solver.
    with (w/f'case{idx}').open('w') as f:
        print(g.n,b,g.e,*d['ledger']['rounds'],file=f)
        np.savetxt(f,np.c_[g.i,g.j,g.marks,g.axis],fmt='%d')
        np.savetxt(f,z,fmt='%d')
    print(idx,raw,data['full'],data['local']['moves'],data['route']['moves'],flush=True)
    return data

if __name__=='__main__':
    root,w=map(Path,sys.argv[1:]);w.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(4) as p:data=list(p.map(run,[(root,w,i) for i in range(136,140)]))
    dump(w/'ledger.json',data)
