"""The frozen test of GLASS.md: how strongly do cells without order scatter light?
python glass.py run      about a quarter of an hour on four cores; writes glass_runs.json
python glass.py score    once; writes glass.json"""
import sys,os,json,time
import numpy as np
from itertools import product,permutations
from collections import defaultdict
from multiprocessing import Pool
from scipy.spatial import Delaunay
from scipy.sparse import csr_matrix
from scipy.optimize import least_squares
HERE=os.path.dirname(os.path.abspath(__file__));PC=3.0857e16;HC=1.973269804e-7;LP=1.616255e-35
def points(kind,m,seed):# in a box of side 1, closed on itself. Without order; or a body-centred grid of m points, each moved a little at random; or the grid itself, moved by next to nothing
    g=np.random.default_rng(seed)
    if kind.startswith('without order'):return g.random((m,3))
    n=round((m/2)**(1/3));assert 2*n**3==m;x=np.array(list(product(range(n),repeat=3)),float);x=np.concatenate([x,x+.5])/n;return (x+g.normal(size=x.shape)*{'hidden order':.22,'crystal':.002}[kind]/n)%1
def cells(p):# the cells between the points, closed on itself: walls with their size and place, and around each link the ring of walls
    m=len(p);w=max(.12,2.6/m**(1/3));Q=[p];I=[np.arange(m)]
    for s in product((-1,0,1),repeat=3):
        if any(s):q=p+s;k=((q>-w)&(q<1+w)).all(1);Q.append(q[k]);I.append(np.nonzero(k)[0])
    Q=np.concatenate(Q);I=np.concatenate(I);T=Delaunay(Q).simplices;c=Q[T].mean(1);T=T[((c>=0)&(c<1)).all(1)];n=len(T)
    # a wall is known by its three points and where it lies, folded back into the box
    F=np.concatenate([np.delete(T,j,1) for j in range(4)]);own=np.tile(np.arange(n),4);opp=np.concatenate([T[:,j] for j in range(4)]);x=Q[F];mid=x.mean(1);key=np.concatenate([np.sort(I[F],1),np.round((mid%1)*1e6).astype(int)%10**6],1);o=np.lexsort(key.T[::-1]);k=key[o]
    assert len(o)%2==0 and (k[::2]==k[1::2]).all(),'a wall without a partner';a,b=o[::2],o[1::2];W=len(a);area=np.cross(x[a,1]-x[a,0],x[a,2]-x[a,0])/2;out=mid[a]-Q[opp[a]];area*=np.sign((area*out).sum(1))[:,None]# points from the first cell to the second
    # rings: C[ring, wall]. Around a link pq of a wall pqr: does the wall point the way a right-handed turn about pq goes?
    R=[];Wn=[];S=[];K=[]
    for i,j,l in((0,1,2),(1,2,0),(0,2,1)):
        P_,Q_,R_=(x[a][:,t] for t in(i,j,l));e=Q_-P_;ia,ib=I[F[a][:,i]],I[F[a][:,j]];sw=ia>ib;e=np.where(sw[:,None],-e,e);turn=np.cross(e,R_-P_);S.append(np.sign((turn*area).sum(1)));lm=((P_+Q_)/2)%1;K.append(np.concatenate([np.minimum(ia,ib)[:,None],np.maximum(ia,ib)[:,None],np.round(lm*1e6).astype(int)%10**6],1));Wn.append(np.arange(W))
    u,r=np.unique(np.concatenate(K),axis=0,return_inverse=True);C=csr_matrix((np.concatenate(S),(r.ravel(),np.concatenate(Wn))),shape=(len(u),W));D=csr_matrix((np.concatenate([np.ones(W),-np.ones(W)]),(np.concatenate([own[a],own[b]]),np.concatenate([np.arange(W)]*2))),shape=(n,W))
    assert abs(C@D.T).max()<1e-9,'rings do not close';return n,C,D,area,mid[a]
def look(j):# what pitches does a plane ripple hold? By the exact sum over all of them, up to a time T
    kind,m,seed,shell,T,count=j;t0=time.time();n,C,D,area,x=cells(points(kind,m,seed));side=n**(1/3);
    if 'our law' in kind:r=np.diff(C.indptr);q=.3127*.65**(r-3);C=csr_matrix((C.data*np.repeat(np.sqrt(q/q.mean()),r),C.indices,C.indptr),shape=C.shape)# a ring counts by how readily it turns by chance under give and receive: measured, 0.65 times less for each further wall
    L=(C.T@C).tocsr();v=np.random.default_rng(1).normal(size=L.shape[0])
    for _ in range(60):v=L@v;v/=np.linalg.norm(v)
    top=1.03*(v@(L@v));dt=2/np.sqrt(top);N=int(T/dt);ks=[k for k in product(range(-9,10),repeat=3) if sum(q*q for q in k)==shell and k>(0,0,0)];g=np.random.default_rng(seed+99);g.shuffle(ks);c=np.zeros(N);done=0;nk=2*np.pi*np.sqrt(shell)/side
    M=[]
    for k in ks[:count]:
        k=np.array(k,float);e=np.cross(k,g.normal(size=3));e/=np.linalg.norm(e);M.append((area@e)*np.cos(2*np.pi*(x@k)+g.random()*2*np.pi))
    Y=np.array(M).T;Y/=np.linalg.norm(Y,axis=0);off=float(np.sqrt(((D@Y)**2).sum(0)/(Y**2).sum(0)).mean());A,B=Y,Y-dt*dt/2*(L@Y);c[0]=1
    for i in range(1,N):c[i]=(Y*B).sum()/Y.shape[1];A,B=B,2*B-A-dt*dt*(L@B)
    return dict(kind=kind,points=m,seed=seed,shell=shell,k=float(nk),cells=n,dt=float(dt),signal=c.tolist(),out_of_balance=off,ripples=Y.shape[1],seconds=time.time()-t0)
def spectrum(c,dt,w):# from the signal to how much of each pitch, with a soft end
    N=len(c);h=np.cos(np.pi/2*np.arange(N)/N)**2;th=2*np.arcsin(np.minimum(w*dt/2,1));n=np.arange(N);return np.array([(c*h*np.cos(n*t)*np.where(n>0,2,1)).sum() for t in th])*dt/np.sqrt(np.maximum(1-(w*dt/2)**2,1e-9))/np.pi
def peak(c,dt,k,N=None):# pitch and width of the first strong line; the width that the soft end alone would give is taken out
    c=np.array(c)[:N];T=len(c)*dt;w=np.linspace(.05*k,1.6*k,600);s=spectrum(c,dt,w);i=np.argmax(s);line=lambda p,w:np.exp(p[0])*(np.exp(p[2])/2)**2/((w-p[1])**2+(np.exp(p[2])/2)**2)+p[3];keep=abs(w-w[i])<max(12/T,.25*w[i]);f=least_squares(lambda p:line(p,w[keep])-s[keep],[np.log(s[i]),w[i],np.log(max(3/T,.02*w[i])),0]);one=np.cos(np.arange(len(c))*2*np.arcsin(f.x[1]*dt/2));s1=spectrum(one,dt,w);f1=least_squares(lambda p:line(p,w[keep])-s1[keep],[np.log(s1.max()),f.x[1],np.log(3/T),0]);return float(f.x[1]),float(np.exp(f.x[2])),float(np.exp(f1.x[2])),float(np.exp(f.x[0])*np.pi/2*np.exp(f.x[2]))
BOX=16000;SH=((10,1700),(14,900),(21,420),(33,220),(51,110))# how short the ripple is, and how long to look
KINDS=(('without order',4),('without order, rings as in our law',2),('hidden order',2),('crystal',1))
JOBS=[(k,BOX,40+s,sh,T,8) for sh,T in SH for k,n in KINDS for s in range(n) if k!='crystal' or sh in(14,33)]
def score():
    R=json.load(open(f'{HERE}/glass_runs.json'));T={};D=1400*PC;E=(1.42e15,2.48e15)
    for kind,_ in KINDS:
        rows=[]
        for sh,_ in SH:
            q=[]
            for r in R:
                if (r['kind'],r['shell'])==(kind,sh):
                    for f in(1,.6):w,g,g0,a=peak(r['signal'],r['dt'],r['k'],int(len(r['signal'])*f));q.append((r['k'],w/r['k'],(g-g0)/(w/r['k'])))
            if q:q=np.array(q);a=q[:,2]/q[:,0]**4;rows.append(dict(k=float(q[:,0].mean()),speed=float(q[:,1].mean()),one_over_free_path=float(q[:,2].mean()),over_k4=float(a.mean()),spread=float(a.std())))
        T[kind]=dict(rows=rows)
        if kind!='crystal':x=np.log([r['k'] for r in rows]);y=np.log([max(r['one_over_free_path'],1e-6) for r in rows]);A=float(np.mean([r['over_k4'] for r in rows]));T[kind].update(power=float(np.polyfit(x,y,1)[0]),A=A,depth_if_a_cell_is_a_cubic_Planck_length={f'{e/1e15:g} PeV':float(A*LP**3*(e/HC)**4*D) for e in E},largest_cell_in_Planck_lengths={f'{e/1e15:g} PeV':float((3/(A*(e/HC)**4*D))**(1/3)/LP) for e in E})
    still=max(abs(c['one_over_free_path'])/next(r['one_over_free_path'] for r in T['without order']['rows'] if abs(r['k']/c['k']-1)<.1) for c in T['crystal']['rows']);law=all(3.5<=T[k]['power']<=4.5 for k,_ in KINDS[:2]);out=all(T[k]['depth_if_a_cell_is_a_cubic_Planck_length']['1.42 PeV']>10 for k,_ in KINDS[:3])
    V='nothing is said: the crystal scatters too' if still>.05 else 'not decided: the law of scattering is another one' if not law else 'a glass of cells of Planck size is ruled out' if out else 'a glass is not ruled out';R=dict(verdict=V,crystal_against_no_order=float(still),tables=T);json.dump(R,open(f'{HERE}/glass.json','w'),indent=1);print(V,'| crystal',round(still,4))
    for k,v in T.items():
        print(k,{a:(round(b,3) if isinstance(b,float) else {c:float(f'{d:.3g}') for c,d in b.items()}) for a,b in v.items() if a!='rows'})
        for r in v['rows']:print('   ',{a:round(b,4) for a,b in r.items()})
if __name__=='__main__':
    if sys.argv[1]=='run':
        with Pool(4) as p:R=list(p.imap_unordered(look,JOBS))
        json.dump(R,open(f'{HERE}/glass_runs.json','w'));print('done',len(R),flush=True)
    if sys.argv[1]=='score':score()
