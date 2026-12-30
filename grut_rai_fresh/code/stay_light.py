"""Does a loose end stay light where space is not calm? The turns between cells come from the lengths of the edges, and from nothing else. For DOES_IT_STAY_LIGHT.md.
python stay_light.py check    what has to hold exactly
python stay_light.py run      the frozen test; writes stay_light_runs.json
python stay_light.py score    once; writes stay_light.json
python stay_light.py again    the last part once more; writes stay_light_again_runs.json
python stay_light.py last     once; writes stay_light_again.json"""
import sys,os,json,math,time,itertools as it
ARG9=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np,steps as st
from scipy import sparse as sp
from scipy.linalg import logm,expm
from scipy.sparse.linalg import splu
P2=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]);O2=np.zeros((2,2));GA=np.array([np.block([[O2,-1j*p],[1j*p,O2]]) for p in P2]+[np.block([[O2,np.eye(2)],[np.eye(2),O2]])]);G5=GA[0]@GA[1]@GA[2]@GA[3]
PAIRS=list(it.combinations(range(5),2))
class Net:# places by chance in a closed box, cut into cells by empty spheres. Then the edges can be given any lengths
    def __init__(o,X,box,cells=None):
        o.X,o.box=X,np.asarray(box,float);dens=len(X)/o.box.prod();o.V,o.Z=cells or st.closed_box(X,o.box,2.6*dens**-.25);o.Q=X[o.V]+o.Z*o.box;N=len(o.V);vol=abs(np.linalg.det(o.Q[:,1:]-o.Q[:,:1]))/24;assert abs(vol.sum()/o.box.prod()-1)<1e-9;J=[]
        for c,b in PAIRS:i,j=o.V[:,c],o.V[:,b];z=o.Z[:,b]-o.Z[:,c];f=(i>j)|((i==j)&((z*11.**np.arange(4)).sum(1)<0));J.append(np.where(f[:,None],np.column_stack([j,i,-z]),np.column_stack([i,j,z])))
        o.E,I=np.unique(np.concatenate(J),axis=0,return_inverse=True);o.I=I.reshape(10,N).T;o.v=X[o.E[:,1]]+o.E[:,2:]*o.box-X[o.E[:,0]];o.mid=X[o.E[:,0]]+o.v/2;o.s0=(o.v**2).sum(1);F={};P=[]
        for i in range(5):
            k=[a for a in range(5) if a!=i]
            for c in range(N):
                rr=sorted((int(o.V[c,a]),*map(int,o.Z[c,a]),a) for a in k);b=np.array(rr[0][1:5]);cand=[]
                for lead in [x for x in rr if x[0]==rr[0][0]]:b=np.array(lead[1:5]);cand.append(tuple(sorted((x[0],*(int(u) for u in np.array(x[1:5])-b),x[5]) for x in rr))+(tuple(int(u) for u in b),))
                best=min(cand,key=lambda t:tuple(x[:5] for x in t[:4]));key=tuple(x[:5] for x in best[:4]);cor=[x[5] for x in best[:4]]
                if key in F:e=F.pop(key);P.append((e[0],e[1],c,i,e[2],cor,np.array(e[3])-np.array(best[4])))
                else:F[key]=(c,i,cor,best[4])
        assert not F;o.P=P;o.i=np.array([p[0] for p in P]);o.j=np.array([p[2] for p in P]);m=o.Q.mean(1);o.D=np.array([m[p[2]]+p[6]*o.box-m[p[0]] for p in P])
    def shape(o,s,frame=None):# the cells with these squared edges, each in a frame of its own that lies as near as can be to the frame wanted (none: the frame of the box), and what turns a direction from one cell to the next
        N=len(o.V);L=s[o.I];M=np.zeros((N,5,5))
        for k,(a,b) in enumerate(PAIRS):M[:,a,b]=M[:,b,a]=L[:,k]
        G=(M[:,0,1:,None]+M[:,0,None,1:]-M[:,1:,1:])/2;C=np.linalg.cholesky(G);e=o.Q[:,1:]-o.Q[:,:1];e=e if frame is None else np.einsum('cka,cab->ckb',e,frame(o.Q.mean(1)))
        W=np.einsum('cka,ckb->cab',C,e);u,_,w=np.linalg.svd(W);R=u@w;e=C@R;o.fit=float(abs(e-(o.Q[:,1:]-o.Q[:,:1])).max());o.vol=abs(np.linalg.det(e))/24;p=np.concatenate([np.zeros((N,1,4)),e],1);g=np.linalg.inv(e).transpose(0,2,1);g=np.concatenate([-g.sum(1,keepdims=True),g],1);A=-4*o.vol[:,None,None]*g
        T1=np.array([p[q[0]][q[4]] for q in o.P]);T2=np.array([p[q[2]][q[5]] for q in o.P]);o.A=np.array([A[q[0],q[1]] for q in o.P]);B=np.array([A[q[2],q[3]] for q in o.P]);o.a=np.linalg.norm(o.A,axis=1);b1=np.concatenate([T1[:,1:]-T1[:,:1],-(o.A/o.a[:,None])[:,None]],1).transpose(0,2,1);b2=np.concatenate([T2[:,1:]-T2[:,:1],(B/np.linalg.norm(B,axis=1)[:,None])[:,None]],1).transpose(0,2,1);o.R=b1@np.linalg.inv(b2);o.lop=float(abs(o.R@o.R.transpose(0,2,1)-np.eye(4)).max());o.meet=float(abs(np.einsum('cab,cb->ca',o.R,B)+o.A).max());U=[]
        for R in o.R:w=logm(R).real;U.append(expm(np.einsum('ab,aij,bjk->ik',w,GA,GA)/4) if abs(w).max()>1e-13 else np.eye(4,dtype=complex))
        o.U=np.array(U);o.S=np.zeros(N);np.add.at(o.S,o.i,o.a);np.add.at(o.S,o.j,o.a);return o
    def law(o,q=np.zeros(4)):# the old rule of the loose end: through a wall in step with its size, and only if it points that way
        G=np.einsum('ca,aij->cij',o.A,GA);one=o.a[:,None,None]*np.eye(4);w1=-(one-G)/2@o.U*np.exp(1j*(o.D@q))[:,None,None];w2=-o.U.conj().transpose(0,2,1)@(one+G)/2*np.exp(-1j*(o.D@q))[:,None,None];b=4;N=len(o.vol);r=np.arange(b);row=lambda c:(b*c[:,None,None]+r[None,:,None]+0*r[None,None]).ravel();col=lambda c:(b*c[:,None,None]+r[None,None]+0*r[None,:,None]).ravel();return sp.coo_matrix((np.concatenate([w1.ravel(),w2.ravel(),np.repeat(o.S/2,b)]),(np.concatenate([row(o.i),row(o.j),np.arange(b*N)]),np.concatenate([col(o.j),col(o.i),np.arange(b*N)]))),shape=(b*N,b*N)).tocsc()
    def cost(o,q=np.zeros(4),full=False):# what is left when only the even state is watched, per volume. At nought: what an end at rest costs
        V=np.kron(o.vol[:,None],np.eye(4)).astype(complex);X=splu(o.law(q)).solve(V);E=np.linalg.inv(V.T@X/o.vol.sum());return (E,X@E) if full else E
def net(n,box,seed):return Net(np.random.default_rng(seed).random((n,4))*box,box)
def grid(N,box):# places in rows. Each cube is cut into 24 cells, one for each order of the four directions. There are no flat ones
    N=np.array(N);C=np.array(list(it.product(*[range(n) for n in N])));idx=lambda c:np.ravel_multi_index(tuple(c.T),N);V=[];Z=[]
    for p in it.permutations(range(4)):
        c=C.copy();v=[idx(c%N)];z=[c//N]
        for a in p:c=c.copy();c[:,a]+=1;v.append(idx(c%N));z.append(c//N)
        V.append(np.stack(v,1));Z.append(np.stack(z,1))
    return Net(C/N*np.asarray(box,float),box,(np.concatenate(V),np.concatenate(Z)))
def curved(o,eps,L=1.):# the reviewer's world: x is stretched and y is shrunk in waves along z. Smooth equations allow an end without any mass there
    f=lambda z:eps*np.cos(2*np.pi*z/L);g,w=np.polynomial.legendre.leggauss(5);z=o.mid[:,2][:,None]+o.v[:,2][:,None]*g/2;F=f(z);s=o.v[:,2]**2+o.v[:,3]**2+o.v[:,0]**2*(np.exp(2*F)@w)/2+o.v[:,1]**2*(np.exp(-2*F)@w)/2
    def frame(m):F=f(m[:,2]);M=np.zeros((len(m),4,4));M[:,0,0]=np.exp(F);M[:,1,1]=np.exp(-F);M[:,2,2]=M[:,3,3]=1;return M
    return o.shape(s,frame)
def mass(o,h=.02):# the cost at rest, and the mass: the cost over the strength with which the end moves on in time
    E=o.cost();q=np.array([0,0,0,h]);K=(o.cost(q)-o.cost(-q))/2/h;Z=(np.trace(GA[3]@K)/4j).real;return (np.trace(E)/4).real,Z,(np.trace(E)/4).real/Z
def own_ripples(o):# how strongly the edges of a calm net tremble by the law itself: size times turn counts once, sizes in halves of two. Only what the law holds upright is taken, as for ripples of pure shape. Moving places, stretching the box, and what the law pushes away are left out
    from seven_places import one_cell
    H=np.zeros((len(o.s0),)*2);memo={}
    for c,Q in enumerate(o.Q):
        k=tuple(np.round((Q-Q[0]).ravel(),9))
        if k not in memo:memo[k]=one_cell(Q,np.ones(4))[0]
        H[np.ix_(o.I[c],o.I[c])]+=0;np.add.at(H,(o.I[c][:,None],o.I[c][None]),memo[k])
    w,u=np.linalg.eigh(H);cut=1e-8*abs(w).max();up=w>cut;return u[:,up]/np.sqrt(w[up]),(int(up.sum()),int((abs(w)<=cut).sum()),int((w<-cut).sum())),w
def apart(o,rho=1.,q=np.zeros(4)):# the hands kept apart: the old rule, lowered by rho, and of that only the direction and not the size. Neuberger's rule, here on cells without order. Returned: what an end does, seen by the even state, without the constant that this rule always has; and how far the lowered rule stays from nought
    w=np.repeat(o.vol,4)**-.5;K=o.law(q).toarray()*w[:,None]*w[None];A=K-rho*np.eye(len(K));u,s,v=np.linalg.svd(A);W=u@v;D=rho*(np.eye(len(K))+W);U=np.kron(np.sqrt(o.vol)[:,None],np.eye(4))/np.sqrt(o.vol.sum());G=U.T@np.linalg.solve(D+1e-13*np.eye(len(K)),U)-np.eye(4)/2/rho;return G,float(s.min()),D
if __name__=='__main__' and ARG9[1:]==['check']:
    t=time.time();o=net(12,np.full(4,12**.25),3);o.shape(o.s0);D=o.law();U=np.kron(np.ones((len(o.vol),1)),np.eye(4));print('flat: cells',len(o.vol),'even state costs %.0e'%max(abs(D@U).max(),abs(D.T@U).max()),'turns off one by %.0e'%abs(o.R-np.eye(4)).max(),'%.1fs'%(time.time()-t))
    g=np.random.default_rng(1);s=o.s0*(1+.0001*g.normal(size=len(o.s0)));o.shape(s);print('uneven: turns are turns to %.0e'%o.lop,'walls meet to %.0e'%o.meet,'largest turn %.3f, middle %.4f'%(abs(o.R-np.eye(4)).max((1,2)).max(),np.median(abs(o.R-np.eye(4)).max((1,2)))),'every cell balances to %.0e'%abs(sum(np.array([np.bincount(o.i,o.A[:,k],len(o.vol))-np.bincount(o.j,np.einsum('cba,cb->ca',o.R,o.A)[:,k],len(o.vol)) for k in range(4)]))).max())
    y=np.random.default_rng(2).normal(size=4*len(o.vol))+1j*np.random.default_rng(3).normal(size=4*len(o.vol));Y=y.reshape(-1,4);r=Y[o.i]-np.einsum('cij,cj->ci',o.U,Y[o.j]);print('the reviewer\'s square: left %.10f right %.10f'%(np.vdot(y,o.law()@y).real,.5*(o.a*(abs(r)**2).sum(1)).sum()))
    E,P=o.cost(full=True);p=P.reshape(-1,4,4);r=p[o.i]-o.U@p[o.j];H=(E+E.conj().T)/2;K=np.einsum('c,cji,cjk->ik',o.a,r.conj(),r)/2/o.vol.sum();print('cost at rest, two ways: %.8f and %.8f'%(np.trace(H).real/4,np.trace(K).real/4),'worst entry %.0e'%abs(H-K).max(),'hands: G5 D G5 = D+ to %.0e'%abs((sp.kron(sp.eye(len(o.vol)),G5)@o.law()@sp.kron(sp.eye(len(o.vol)),G5)-o.law().conj().T)).max())
JOBS=[('apart',(2,2,2,2),s,h) for s in(1411,1412) for h in(.1,.2)]+[('apart',(2,2,2,2),0,0.)]+[('smooth',N,0,e) for e in(.4,.2) for N in(48,24,12)]+[('rows',(2,2,2,2),s,.1) for s in range(1401,1409)]+[('rows',(2,2,2,3),s,.1) for s in(1421,1422)]+[('chance',n,s,1e-4) for n,s in((10,1431),(10,1432),(12,1433),(12,1434))]
SOFTQ=np.array([.6,0,0,0])
def trembling(o,x,h):# if a cell folds, a third less, until none does. The strength that was used is told
    while 1:
        try:o.shape(o.s0+h*x);return h
        except np.linalg.LinAlgError:h*=2/3
def job(j):
    kind,n,seed,h=j;t=time.time();R=dict(kind=kind,net=n,seed=seed,strength=h);g=np.random.default_rng(seed)
    if kind=='smooth':c,Z,m=mass(curved(grid((1,1,n,1),(1/n,1/n,1.,1/n)),h));R.update(mass=float(m))
    else:
        o=net(n,np.full(4,n**.25),seed) if kind=='chance' else grid(n,np.array(n,float));o.shape(o.s0)
        if h:B,c,_=own_ripples(o);x=B@g.normal(size=B.shape[1]);h=trembling(o,x,h);R['strength']=h
        if kind=='apart':G,gap,D=apart(o);R.update(mass_part=float(abs(G5@G@G5+G).max()),stays_from_nought=gap,old_rule=float(np.trace(o.cost()).real/4) if h else 0.,light=int((np.linalg.svd(D,compute_uv=False)<1e-9).sum()) if not h else None)
        else:
            R.update(mass=float(np.trace(o.cost()).real/4))
            if kind=='rows':G=np.linalg.inv(o.cost(SOFTQ));R.update(goes=[G.real.tolist(),G.imag.tolist()])
            if n==(2,2,2,2) and trembling(o,x,2*h)==2*h:R.update(finer=float(np.trace(o.cost()).real/4)*2)# cells half as large, and the same law: twice the trembling, and masses are told per half a step
    return dict(R,seconds=time.time()-t)
if __name__=='__main__' and ARG9[1:]==['run']:
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(job,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/stay_light_runs.json','w'),indent=1);print('done',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and ARG9[1:]==['score']:
    A=json.load(open(f'{HERE}/stay_light_runs.json'));k=lambda s:[a for a in A if a['kind']==s];pw=[]
    for e in(.4,.2):x=sorted((a['net'],a['mass']) for a in k('smooth') if a['strength']==e);pw.append(float(-np.polyfit(np.log([a for a,_ in x]),np.log([m for _,m in x]),1)[0]))
    w=[a['mass']/a['strength']**2 for a in k('rows')];c=[a['mass']/a['strength']**2 for a in k('chance')];G=np.mean([np.array(a['goes'][0])+1j*np.array(a['goes'][1]) for a in k('rows') if a['net']==[2,2,2,2]],0);E=np.linalg.inv(G);avg=float(np.trace(E).real/4/.01);fin=[a['finer']/a['mass'] for a in k('rows') if 'finer' in a];P=k('apart');mp=max(a['mass_part'] for a in P if a['strength']);gap=min(a['stays_from_nought'] for a in P);cl=[a['light'] for a in P if not a['strength']][0]
    V=dict(mass_from_smooth_curvature_is_an_artefact='yes' if all(.8<=p<=1.2 for p in pw) else 'no' if max(pw)<=.2 else 'not decided',old_rule_stays_light_against_the_laws_own_ripples='no' if min(w+c+[avg])>=.5 else 'yes' if max(w+c+[avg])<=.01 else 'not decided',hands_apart_stay_light='yes' if mp<=1e-8 and gap>=.2 and cl==4 else 'no' if mp>=1e-3 else 'not decided')
    json.dump(dict(verdicts=V,falls_with_the_power=pw,weight_on_rows=[min(w),float(np.median(w)),max(w)],weight_on_nets_by_chance=[min(c),float(np.median(c)),max(c)],weight_of_the_mean_end=avg,cells_half_as_large_make_it_heavier_by=[min(fin),max(fin)],hands_apart=dict(mass_part=mp,stays_from_nought=gap,light_states=cl,old_rule_there=[a['old_rule'] for a in P if a['strength']])),open(f'{HERE}/stay_light.json','w'),indent=1);print(open(f'{HERE}/stay_light.json').read())
def kept(j):# hands apart once more: nothing is added to the rule, and what is told is the mass itself
    kind,n,seed,h=j;t=time.time();o=net(n,np.full(4,n**.25),seed) if kind=='chance' else grid(n,np.array(n,float));o.shape(o.s0);w=np.repeat(o.vol,4)**-.5
    def rule():K=o.law().toarray()*w[:,None]*w[None];u,s,v=np.linalg.svd(K-np.eye(len(K)));return np.eye(len(K))+u@v,float(s.min())
    D,g0=rule();calm=int((np.linalg.svd(D,compute_uv=False)<1e-9).sum());B,c,_=own_ripples(o);x=B@np.random.default_rng(seed).normal(size=B.shape[1]);h=trembling(o,x,h);w=np.repeat(o.vol,4)**-.5;D,g1=rule();U=np.kron(np.sqrt(o.vol)[:,None],np.eye(4))/np.sqrt(o.vol.sum());f=lambda e:(lambda E:float(abs(G5@E@G5+E).max()/2))(np.linalg.inv(U.T@np.linalg.solve(D+e*np.eye(len(D)),U)-np.eye(4)/2));return dict(kind=kind,net=n,seed=seed,strength=h,light_when_calm=calm,stays_from_nought=min(g0,g1),mass=f(0.),mass_if_a_millionth_is_put_in=f(1e-6),old_rule=float(np.trace(o.cost()).real/4),seconds=time.time()-t)
if __name__=='__main__' and ARG9[1:]==['again']:
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(kept,[('rows',(2,2,2,2),s,h) for s,h in((1451,.1),(1452,.2),(1453,.1),(1454,.2))]+[('chance',10,s,1e-4) for s in(1461,1462,1463,1464)],chunksize=1)
    json.dump(A,open(f'{HERE}/stay_light_again_runs.json','w'),indent=1);print('done',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and ARG9[1:]==['last']:
    A=json.load(open(f'{HERE}/stay_light_again_runs.json'));V={}
    for k in('rows','chance'):P=[a for a in A if a['kind']==k];seen=all(.3e-6<=a['mass_if_a_millionth_is_put_in']<=3e-6 for a in P);m=max(a['mass'] for a in P);g=min(a['stays_from_nought'] for a in P);c=[a['light_when_calm'] for a in P];V[k]='nothing is said' if not seen else 'yes' if m<=1e-8 and g>=.2 and set(c)=={4} else 'no' if m>=1e-3 or min(c)>4 else 'not decided'
    json.dump(dict(hands_apart_stay_light=V,cases=A),open(f'{HERE}/stay_light_again.json','w'),indent=1);print(V);[print({k:(float('%.2e'%v) if isinstance(v,float) else v) for k,v in a.items()}) for a in A]
