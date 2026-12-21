"""Project a displacement onto every exactly endpoint-silent private mode of the full plateau."""
from cluster import *
from fractions import Fraction
from collections import defaultdict,deque
import scipy.sparse as sp

def cycles(a,b,n):
    # The sine mode with odd j has equal endpoint forces. A sublattice sign
    # changes the sum constraint to a difference constraint. Orient the cycle
    # first and undo that sign separately.
    p=np.arange(n);forest=defaultdict(list)
    def find(x):
        while x!=p[x]:
            p[x]=p[p[x]];x=p[x]
        return x
    r=[];c=[];d=[];count=0
    for k,(i,j) in enumerate(zip(a.tolist(),b.tolist())):
        s,t=find(i),find(j)
        if s!=t:
            p[s]=t;forest[i].append((j,k,1));forest[j].append((i,k,-1))
            continue
        queue=deque([j]);parent={j:None}
        while i not in parent:
            h=queue.popleft()
            for u,e,sign in forest[h]:
                if u not in parent:parent[u]=(h,e,sign);queue.append(u)
        r.append(count);c.append(k);d.append(1)
        while i!=j:
            i,e,sign=parent[i];r.append(count);c.append(e);d.append(sign)
        count+=1
    return sp.csr_matrix((np.array(d,dtype=float),(r,c)),shape=(count,len(a)))
def modes(w,i):
    folder=w/f'chart{i}'
    n,b,e,M=map(int,(folder/'size').read_text().split())
    edges=np.fromfile(folder/'edges',dtype=np.int32).reshape(-1,3)[b:]
    pos=np.fromfile(folder/'points',dtype=np.int32).reshape(-1,3)
    l=np.fromfile(folder/'length',dtype=np.int32)
    N=n+M;start=n+np.cumsum(l-1)-(l-1)
    groups=defaultdict(list)
    for h in sorted(set(l)):
        for j in range(1,h):groups[Fraction(int(j),int(h))].append(int(h))
    ids_all=[];data=[];first=None;force_error=0.
    for f,ls in sorted(groups.items()):
        ids=np.flatnonzero(np.isin(l,ls));a,c=edges[ids,:2].T
        R=cycles(a,c,n)
        if not R.shape[0]:continue
        odd=f.numerator%2==1
        if odd:R=R.multiply(1-2*(pos[a].sum(axis=1)%2)).tocsr()
        cancel=sp.csr_matrix((np.r_[np.ones(len(ids)),np.full(len(ids),1. if odd else -1.)],
                  (np.r_[a,c],np.tile(np.arange(len(ids)),2))),shape=(n,len(ids)))
        assert (cancel@R.T).nnz==0
        assert all(x%2==1 for x in ls)
        ids_all.append((ids,f,R,np.linalg.inv((R@R.T).toarray())))
        data.append([str(f),ls,R.shape[0]])
        if f==Fraction(1,3):
            R3=cycles(*edges[l==3,:2].T,n)
            row=R3[0];ee=np.flatnonzero(l==3)[row.indices]
            first=ee,row.data*(1-2*(pos[edges[ee,0]].sum(axis=1)%2))
    def project(p,v):
        # Each equal-frequency class uses mass-orthonormal sine coefficients.
        # Constant equilibrium w=1/8 defines the reference energy at all readings.
        total=0.
        for ids,f,R,L in ids_all:
            h=l[ids];x=np.zeros(len(h));y=x.copy()
            for j in range(1,max(h)):
                mask=h>j;ii=start[ids[mask]]+j-1
                unit=np.sqrt(972.)/h[mask]*np.sin(np.pi*j*float(f))
                x[mask]+=unit*p[ii]*h[mask]/486
                y[mask]+=unit*v[ii]
            xx,yy=R@x,R@y
            om2=(4*486/8)*np.sin(np.pi*float(f)/2)**2
            total+=.5*(om2*(xx@L@xx)+yy@L@yy)
        return total
    P,phi=np.fromfile(w/f'pocket{i}.heat').reshape(2,N)
    meta=json.loads((w/'thermal.json').read_text())
    stake=next(q['emitter_energy'] for q in meta if q['index']==i and 'total' in q)
    row=dict(index=i,groups=data,modes=sum(x[-1] for x in data),
             emitter_fraction=project(phi,P)/stake)
    if i>=158:
        seed=int(np.loadtxt(w/f'seed{i}_256.log',max_rows=1)[0])
        p=np.zeros(N);p[start[seed]:start[seed]+2]=1
        row.update(seed_projection=project(p,p*0)/(.5*3/8*2))
    if i==159:
        ids,signs=first;p=np.zeros(N)
        for edge,sign in zip(ids,signs):
            p[start[edge]:start[edge]+2]=sign*np.sqrt(.25/(len(ids)*3/8))
        assert abs(project(p,p*0)-.25)<1.e-12
        np.r_[p*0,p].tofile(w/'cycle.heat')
        row['cycle']=ids;row['runs']=[]
        for tag,steps in [('darkfixed',256),('dark',128),('dark',256),('dark',512)]:
            dest=w/f'{tag}{steps}'
            cmd=[w/'darktest',folder,dest,steps,'free',tag,0,0,16,0,w/'cycle.heat']
            subprocess.run(list(map(str,cmd)),check=True)
            q,x,s,y,a,_=load(dest);states=np.fromfile(str(dest)+'.state').reshape(17,2,N)
            vals=[project(p,v)/.25 for p,v in states]
            deg=np.bincount(np.fromfile(folder/'edges',dtype=np.int32).reshape(-1,3)[:,:2].ravel(),minlength=n)
            mass=6/deg*((60-deg)/54)**2
            own=np.isin(np.arange(len(q)),ids)
            row['runs'].append(dict(tag=tag,steps=steps,on_cycle_early=int(sum(q[own,9]>0)),
                other_early=int(sum(q[~own,9]>0)),other_misses=int(sum(q[~own,10]>0)),on_cycle_misses=int(sum(q[own,10]>0)),
                occupancy=x[:,ids],projected=vals,drift=max(abs(s[:,8]))/.25,
                site_kinetic=np.sum(states[:,1,:n]**2/mass,axis=1)/.5,
                visible=max(abs(y.ravel()))))
            print(tag,steps,vals[3],vals[12],vals[-1],flush=True)
    print(i,row['modes'],row['emitter_fraction'],flush=True)
    return row
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off',HERE/'collective.cpp','-o',w/'darktest'],check=True)
    dump(w/'dark.json',[modes(w,i) for i in [152,153,158,159,160,161]])
