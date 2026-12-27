"""What are the twelve free choices of issue 36? For TWELVE.md. An independent rebuild, and what the law of the steps says about them.
python twelve.py          seconds; writes twelve.json
python twelve.py world    a minute; adds what happens in a spacetime without order"""
import os,sys,json
import numpy as np
from itertools import combinations
HERE=os.path.dirname(os.path.abspath(__file__));rk=lambda M,t=1e-9:int((np.linalg.svd(M,compute_uv=False)>t*np.linalg.norm(M,2)).sum()) if M.size else 0
def null(M,t=1e-9):u,s,v=np.linalg.svd(M);r=int((s>t*s[0]).sum());return v[r:]# rows that M sends to nothing
def cell(P):# one four-cell: how its ten sizes and its ten turns change with its ten squared lengths
    pr=list(combinations(range(5),2));tr=list(combinations(range(5),3));L=np.array([(P[a]-P[b])[:,None]*(P[a]-P[b])[None] for a,b in pr]);iu=[(a,b) for a in range(4) for b in range(a,4)];M=np.array([[l[a,b]*(1 if a==b else 2) for a,b in iu] for l in L]);Mi=np.linalg.inv(M);h=np.zeros((4,4,10))
    for k,(a,b) in enumerate(iu):h[a,b]=h[b,a]=Mi[k]
    g=np.linalg.inv(np.hstack([P,np.ones((5,1))]))[:4].T;N=g@g.T;d=-np.einsum('ia,abk,jb->ijk',g,h,g);G=np.zeros((10,10));T=np.zeros((10,10))
    for r,t in enumerate(tr):
        u=P[list(t[1:])]-P[t[0]];q=u@u.T;G[r]=np.sqrt(np.linalg.det(q))/4*np.einsum('ij,ia,abk,jb->k',np.linalg.inv(q),u,h,u);i,j=[x for x in range(5) if x not in t];s=np.sqrt(N[i,i]*N[j,j]);c=N[i,j]/s;T[r]=(d[i,j]/s-c/2*(d[i,i]/N[i,i]+d[j,j]/N[j,j]))/np.sqrt(1-c*c)
    return G,T,abs(np.linalg.det(P[1:]-P[0]))/24
class Cut:# a region cut into four-cells
    def __init__(o,x,cells):
        o.x=x;o.cells=[tuple(sorted(c)) for c in cells];o.E=sorted({e for c in o.cells for e in combinations(c,2)});o.F=sorted({f for c in o.cells for f in combinations(c,3)});e={k:i for i,k in enumerate(o.E)};f={k:i for i,k in enumerate(o.F)};o.H=np.zeros((len(f),len(e)));o.B=np.zeros((len(f),)*2);o.vol=0;seen={}
        for c in o.cells:
            G,T,v=cell(np.array([x[i] for i in c]));o.vol+=v;I=[f[t] for t in combinations(c,3)];K=[e[t] for t in combinations(c,2)]
            for a,i in enumerate(I):o.H[i]=0;o.H[i,K]=G[a]
            o.B[np.ix_(I,I)]+=T@np.linalg.inv(G)# how the turns answer to the sizes
            for t in combinations(c,4):seen[t]=seen.get(t,0)+1
        rim={f for t,n in seen.items() if n==1 for f in combinations(t,3)};o.inner=[i for i,k in enumerate(o.F) if k not in rim];o.rim=[i for i,k in enumerate(o.F) if k in rim]
    def move(o,v):# what moving place v does to the sizes
        D=np.zeros((len(o.E),4))
        for i,(a,b) in enumerate(o.E):
            if v in(a,b):w=b if v==a else a;D[i]=2*(o.x[v]-o.x[w])
        return o.H@D
    def fill(o):# the law of the steps: on every inner contact the turns add up to nothing. Sizes on the rim are given
        Bi=o.B[np.ix_(o.inner,o.inner)];X=np.zeros((len(o.F),len(o.rim)));X[o.rim]=np.eye(len(o.rim));sol,_,r,_=np.linalg.lstsq(Bi,-o.B[np.ix_(o.inner,o.rim)],rcond=1e-10);X[o.inner]=sol;miss=abs(Bi@sol+o.B[np.ix_(o.inner,o.rim)]).max();return X,len(o.inner)-r,float(miss)# answers, how many are left free, and whether they solve it
def five(c,p):return [tuple(a for a in c if a!=v)+(p,) for v in c]
def copied(x,c,j):# the issue's rule for a cut: the cell c keeps its own flat shape, and place j sits in it
    one=Cut(x,five(c,j));G,_,_=cell(np.array([x[i] for i in c]));pe=list(combinations(c,2));bary=np.linalg.solve(np.vstack([np.array([x[i] for i in c]).T,np.ones(5)]),np.append(x[j],1));K=np.zeros((len(one.E),10))
    for i,(a,b) in enumerate(one.E):
        if j not in(a,b):K[i,pe.index((a,b))]=1
        else:
            z=np.array([float(k==(a if b==j else b)) for k in c])-bary
            for m,(u,v) in enumerate(pe):K[i,m]=-z[c.index(u)]*z[c.index(v)]
    return one,list(combinations(c,3)),one.H@K@np.linalg.inv(G)
def carry(par,new,x,c,j):# all sizes of a cut region, carried over one more cut of cell c by place j
    one,pf,C=copied(x,c,j);S=np.zeros((len(new.F),len(par.F)))
    for i,f in enumerate(new.F):
        if j not in f:S[i,par.F.index(f)]=1
        else:
            for m,w in enumerate(pf):S[i,par.F.index(w)]=C[one.F.index(f),m]
    return S
def solve_in(par,new,x,cells):# all sizes carried over a step that replaces some cells: the law is solved on the new inner contacts, the rest stays
    q=Cut(x,cells);X,free,miss=q.fill();S=np.zeros((len(new.F),len(par.F)))
    for i,f in enumerate(new.F):
        if f in par.F and (f not in q.F or q.F.index(f) in q.rim):S[i,par.F.index(f)]=1
        else:
            for m,r in enumerate(q.rim):S[i,par.F.index(q.F[r])]=X[q.F.index(f),m]
    return S,free,miss
unit=lambda M:M/np.maximum(np.linalg.norm(M,axis=0),1e-300)
def patch():# the patch of the issue, with its own numbers
    x={i+1:np.eye(4)[i] for i in range(4)};x[0]=np.array([1,2,4,8])/100;x[5]=-np.array([1.,2,3,4]);base={j:tuple(i for i in range(6) if i!=11-j) for j in(6,7,8)}
    for j,c in base.items():x[j]=sum(x[i] for i in c)/5
    R={};old=Cut(x,base.values());new=Cut(x,[q for j,c in base.items() for q in five(c,j)]);ok=[];left=[]
    for j,c in base.items():
        one,pf,C=copied(x,c,j);X,free,miss=one.fill();C=C[:,[pf.index(one.F[i]) for i in one.rim]];D=one.move(j)[one.inner];ok.append(miss<1e-7 and rk(D)==4 and rk(np.hstack([unit(D),(C-X)[one.inner]/np.linalg.norm(X)]),1e-7)==4);left.append(int(free))
    R['1. inside a cut cell the law gives the copy, up to where the new place sits']=dict(holds=bool(all(ok)),left_free_by_the_law=left)
    near=lambda K,o:[i for i,f in enumerate(K) if any(set(f)<=set(q) and {1,2}<=set(q) for q in o.cells)];kept=near(new.F,new);true=new.H[np.ix_(kept,near(new.E,new))];hand=[]
    for j,c in base.items():par=Cut(x,[q for k,cc in base.items() for q in(five(cc,k) if k!=j else [cc])]);hand.append(unit(carry(par,new,x,c,j)[np.ix_(kept,near(par.F,par))]))
    S=np.eye(len(old.F));par=old
    for m,(j,c) in enumerate(base.items()):nxt=Cut(x,[q for k,cc in base.items() for q in(five(cc,k) if k<=j else [cc])]);S=carry(par,nxt,x,c,j)@S;par=nxt
    n=null(np.hstack([unit(true),unit(S[kept])]).T);R['2. the ranks of the issue, rebuilt']=dict(readings=len(kept),lengths=true.shape[1],true_shapes=rk(unit(true)),all_parents_and_true_shapes=rk(np.hstack([unit(true)]+hand)),free_choices=len(n))
    X,free,miss=new.fill();P=unit(np.hstack([X]+[new.move(j) for j in(6,7,8)]));g=np.random.default_rng(1).normal(size=len(kept));R['3. the twelve, read on everything the law lets through']=dict(law_solved_to=miss,left_free_by_the_law=int(free),kinds_that_pass=rk(P,1e-8),largest_reading=float(abs(n@P[kept]).max()),a_reading_at_random_gives=float(abs(g/np.linalg.norm(g)@P[kept]).max()));return R
def routes(seed,pair=(0,1),edge=(1,2)):# one region of six places. Two routes: each takes away a cell the other would cut, and both end in one and the same cut
    rng=np.random.default_rng(seed)
    while 1:# three places against three
        P=rng.normal(size=(6,4));l=np.linalg.svd(np.hstack([P,np.ones((6,1))]).T)[2][-1];l=l*np.sign(l[0])
        if min(l[:3])>.25 and max(l[3:])<-.25:break
    x={i:P[i] for i in range(6)};cells=[tuple(i for i in range(6) if i!=k) for k in(5,4,3)];A,B=[cells[i] for i in pair];rest=[c for c in cells if c not in(A,B)];tet=tuple(sorted(set(A)&set(B)));ta=next(i for i in A if i not in B);tb=next(i for i in B if i not in A);m=sum(x[i] for i in tet)/4
    for e in(.3,.1,.03,.01):# the new place sits in A, near the wall to B, so that the last step is a proper one
        x[6]=m+e*(x[ta]-m);bip=lambda k:[tuple(sorted([a for a in tet if a!=v]+[6,k])) for v in tet];end=Cut(x,bip(ta)+bip(tb)+rest);a=Cut(x,cells)
        if abs(end.vol-a.vol)<1e-9:break
    else:return routes(seed+1000,pair,edge)
    S={};mid={}
    for n,cut,k in(('A',A,tb),('B',B,ta)):mid[n]=Cut(x,five(cut,6)+[q for q in cells if q!=cut]);S[n]=carry(a,mid[n],x,cut,6);S[n+' end'],free,miss=solve_in(mid[n],end,x,bip(k));assert free==0 and miss<1e-6,(free,miss)
    T1=S['A end']@S['A'];T2=S['B end']@S['B'];M=end.move(6);Q=np.linalg.qr(M)[0];out=lambda Y:Y-Q@(Q.T@Y);D=out(T1-T2);R=dict(places=6,sizes_at_the_start=len(a.F),lengths_at_the_start=len(a.E),the_routes_agree_on_true_shapes=bool(np.linalg.norm(D@a.H)<1e-6*np.linalg.norm(T1@a.H)),kinds_of_data_on_which_they_differ=rk(D/np.linalg.norm(T1),1e-7))
    # is there one way to read the edge that agrees on every cut and every route? Unknowns: a reading for each of the four cuts
    Xa=a.fill()[0];four=null(unit(a.H).T);R['the four of the uncut region, read on what the law lets through']=dict(largest=float(abs(four@unit(Xa)).max()),kinds_felt=rk(four@unit(Xa),1e-7));cuts=[a,mid['A'],mid['B'],end];off=np.cumsum([0]+[len(c.F) for c in cuts]);rows=[];rhs=[]
    for i,c in enumerate(cuts):y=np.zeros((len(c.E),off[-1]));w=np.linalg.norm(c.H,axis=0);y[:,off[i]:off[i+1]]=(c.H/w).T;rows.append(y);r=np.zeros(len(c.E));r[c.E.index(edge)]=1/w[c.E.index(edge)];rhs.append(r)
    for i,j,s in((0,1,S['A']),(0,2,S['B']),(1,3,S['A end']),(2,3,S['B end'])):y=np.zeros((s.shape[1],off[-1]));y[:,off[j]:off[j+1]]=s.T;y[:,off[i]:off[i+1]]-=np.eye(s.shape[1]);rows.append(y);rhs.append(np.zeros(s.shape[1]))
    G=np.vstack(rows);b=np.concatenate(rhs);G,b=G/np.linalg.norm(G,axis=1)[:,None],b/np.linalg.norm(np.vstack(rows),axis=1);z=np.linalg.lstsq(G,b,rcond=1e-10)[0];N=null(G,1e-10);R['one reading for all routes']=dict(exists=bool(abs(G@z-b).max()<1e-6),misses_by=float(abs(G@z-b).max()),free_in_all=len(N),free_at_the_start=rk(N[:,:off[1]],1e-7) if len(N) else 0,free_at_the_start_without_the_routes=len(a.F)-rk(a.H));fix=N@null(N[:,:off[1]].T,1e-9).T if 0 else null(N[:,:off[1]].T,1e-9)@N;ab=slice(off[1],off[3]);R['free in the two cuts, once the start is chosen']=dict(each_cut_by_itself=[len(null(np.hstack([unit(mid[k].H),unit(S[k])]).T)) for k in 'AB'],both_with_a_common_end=rk(fix[:,ab],1e-7),free_in_the_end_by_itself=len(fix)-rk(fix[:,ab],1e-7));return R
def world():# a spacetime without order. Cut one cell further, push along a free choice, and see who feels it
    sys.argv=['steps.py','n'];import steps as s
    from scipy.sparse.linalg import lsqr
    rng=np.random.default_rng(77);box=np.array([3.,3,3,4]);n=int(box.prod());Xp=rng.random((n,4))*box;V,Z=s.closed_box(Xp,box,2.8);Q=Xp[V]+Z*box;vol=abs(np.linalg.det(Q[:,1:]-Q[:,:1]))/24;assert abs(vol.sum()/box.prod()-1)<1e-9
    c=int(np.argsort(vol)[-3]);p=Q[c].mean(0);w=np.floor(p/box).astype(int);Xp=np.vstack([Xp,p-w*box]);kids=[];kz=[]
    for v in range(5):keep=[i for i in range(5) if i!=v];kids.append(np.append(V[c][keep],n));kz.append(np.vstack([Z[c][keep],w]))
    V=np.vstack([np.delete(V,c,0),kids]);Z=np.concatenate([np.delete(Z,c,0),kz]);o=s.law(Xp,V,Z,box);b=s.by_size(o)
    x={i:Q[c][i] for i in range(5)};x[5]=p;one,pf,C=copied(x,(0,1,2,3,4),5);free=null(np.hstack([unit(one.H),unit(C)]).T);ids={}
    for v in range(5):
        keep=[i for i in range(5) if i!=v]+[5]
        for r,f in enumerate(combinations(range(5),3)):ids[tuple(keep[q] for q in f)]=b['I'][len(V)-5+v,r]
    at=np.array([ids[f] for f in one.F]);m=b['contacts'];Gs=np.zeros((m,10));iu=[(i,j) for i in range(4) for j in range(i,4)]
    for k,(i,j) in enumerate(iu):# the box as a whole changing its shape: this is no answer to a push inside it
        l=o['v'][:,i]*o['v'][:,j];Gs[b['I'].ravel(),k]=np.einsum('cab,cb->ca',np.linalg.inv(b['inv']),l[o['I']]).ravel()
    idle=np.hstack([b['D'].toarray(),Gs]);near=np.unique(b['I'][np.isin(V,V[-5:]).sum(1)>=4]);bal=null(unit(idle[near]).T,1e-9);J=np.zeros((m,len(free)+3));J[at,:len(free)]=free.T;g=np.random.default_rng(3).normal(size=(3,len(bal)))@bal;J[near,len(free):]=(g/np.linalg.norm(g,axis=1)[:,None]).T
    y,miss=s.solve(b['H'],b['D'],J);felt=[]
    for k in range(J.shape[1]):src=at if k<len(free) else near;out=np.setdiff1d(np.arange(m),src);z=np.linalg.lstsq(idle[out],y[out,k],rcond=1e-11)[0];felt.append(float(np.linalg.norm(y[out,k]-idle[out]@z)/np.linalg.norm(y[src,k]-idle[src]@z)))
    return dict(places=n+1,contacts=int(m),equations_solved_to=float(miss),free_choices_in_the_cell=len(free),felt_outside_for_a_push_along_each_free_choice=felt[:len(free)],for_comparison_balanced_pushes_on_the_cell_and_its_neighbours=felt[len(free):])
if __name__=='__main__':
    R=dict(patch=patch());R['spacetime without order']=world();R['routes']=[dict(region=s,cells=p,**routes(s,p)) for s in range(4) for p in((0,1),(0,2),(1,2))];json.dump(R,open(f'{HERE}/twelve.json','w'),indent=1);print(json.dumps({k:v for k,v in R.items() if k!='routes'},indent=1));[print(r) for r in R['routes']]
