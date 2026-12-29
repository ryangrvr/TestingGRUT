"""Is the strength of the counted force the same in a sector with flux, and does the far force survive when matter is summed? For HOW_MANY_ANSWERS.md.
python balance.py check    against all cases in the smallest closed world
python balance.py run      the frozen tests; writes balance_runs.json
python balance.py score    once; writes balance.json
(first: g++ -O3 -o balance balance.cpp and g++ -O3 -o sweep sweep.cpp, or say with BALANCE and SWEEP where they are)"""
import sys,os,json,time,subprocess,itertools as it
ARG14=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import counted as c
np,sp,sl=c.np,c.sp,c.sl
from scipy.sparse.linalg import cg
TMP=os.environ.get('TMPDIR','/tmp');EXE=os.environ.get('BALANCE','./balance')
def pieces(o,w=None):# the pieces of a net, each with its four walls and their signs, and the five pieces of each cell
    c3={frozenset(t):i for i,t in enumerate(it.combinations(range(5),3))};n=len(o.V);i=np.arange(n);R=[];tail=[]
    for m in range(5):
        k=[x for x in range(5) if x!=m];q=o.order[:,k];W=[]
        for j in range(4):t=q[:,[x for x in range(4) if x!=j]];W.append(o.I[i,np.array([c3[frozenset(map(int,u))] for u in t])])
        R.append(np.stack(W,1))
    A=np.concatenate(R);P,I=np.unique(A,axis=0,return_inverse=True);assert len(P)*2==len(A);o.P=P;o.cp=I.reshape(5,n).T;o.ps=np.tile([1,-1,1,-1],(len(P),1));return o
def run(o,w,mode,z,warm,blocks,per,seed,n=None):
    f=f'{TMP}/b{os.getpid()}_{seed}.bin'
    with open(f,'wb') as h:
        np.array([len(o.E),len(o.F),len(o.P),len(o.V),len(w),warm,blocks,per,seed,mode],np.int64).tofile(h);np.array([z],float).tofile(h)
        for a in(o.e,o.s,o.n if n is None else n,o.P,o.ps,o.cp):np.asarray(a).astype(np.int32).tofile(h)
        np.asarray(w).astype(float).tofile(h)
    p=subprocess.run([EXE,f,f+'.n'],capture_output=True,text=True);os.remove(f);assert p.returncode==0,p.stderr;m=np.fromfile(f+'.n',np.int32);os.remove(f+'.n');return np.array([[float(x) for x in l.split()] for l in p.stdout.splitlines()]),float(p.stderr),m
def make(kind,N,seed):
    g=np.random.default_rng(seed)
    if kind=='chance':box=np.full(4,N**.25);X=g.random((N,4))*box;V,Z=sl.st.closed_box(X,box,2.6)
    else:
        m=round(N**.25);box=np.full(4,float(m));C=np.array(list(it.product(range(m),repeat=4)));X=C.astype(float);V=[];Z=[]
        for p in it.permutations(range(4)):
            q=C.copy();v=[np.ravel_multi_index(tuple((q%m).T),(m,)*4)];z=[q//m]
            for b in p:q=q.copy();q[:,b]+=1;v.append(np.ravel_multi_index(tuple((q%m).T),(m,)*4));z.append(q//m)
            V.append(np.stack(v,1));Z.append(np.stack(z,1))
        V=np.concatenate(V);Z=np.concatenate(Z)
    o=pieces(c.Walls(V,Z,g.permutation(N)));o.X,o.box,o.Q=X,box,X[V]+Z*box;return o
def six():# the smallest closed world
    V=np.array([[v for v in range(6) if v!=k] for k in range(6)]);return pieces(c.Walls(V,np.zeros((6,5,4),int),np.arange(6)))
def seam(o,a,b):# one unit of flux through the plane of a and b, on the walls that lie across both seams, in order
    f=o.F;return f[:,3+a]*(f[:,7+b]-f[:,3+b])
def least(o,k):# the smallest sum of squares that closes and has the same flux: what a field without steps would pay
    A=(o.d.T@o.d).tocsc();b=o.d.T@k;x,i=cg(A,b,rtol=1e-11,maxiter=6000);assert i==0;r=k-o.d@x;return r@r
SWEEP=os.environ.get('SWEEP','./sweep')
def sheet(o,a,b,tries=40,where=1):# a flat sheet, upright on the plane of a and b, and the walls that it goes through, in order along a third direction and then along the fourth. Of some places for it the one with the fewest walls
    f=o.F;P=np.stack([o.X[f[:,0]],o.X[f[:,1]]+f[:,3:7]*o.box,o.X[f[:,2]]+f[:,7:11]*o.box],1);u,v=P[:,1]-P[:,0],P[:,2]-P[:,0];ar=u[:,a]*v[:,b]-u[:,b]*v[:,a];d=[x for x in range(4) if x not in(a,b)];g=np.random.default_rng(where);best=None
    np.seterr(divide="ignore",invalid="ignore")
    for _ in range(tries):
        x0=g.random(2)*o.box[[a,b]];J=[];K=[];R=[]
        for sa in range(-2,3):
            for sb in range(-2,3):
                p=x0+np.array([sa,sb])*o.box[[a,b]]-P[:,0][:,[a,b]];l=(p[:,0]*v[:,b]-p[:,1]*v[:,a])/ar;m=(u[:,a]*p[:,1]-u[:,b]*p[:,0])/ar;h=np.nonzero((l>0)&(m>0)&(l+m<1))[0];J.append(h);K.append(np.sign(ar[h]));R.append(P[h,0][:,d]+l[h,None]*u[h][:,d]+m[h,None]*v[h][:,d])
        J=np.concatenate(J);K=np.concatenate(K).astype(int);R=np.concatenate(R)%o.box[d]
        if len(np.unique(J))==len(J) and (best is None or len(J)<len(best[0])):s=np.lexsort((R[:,1],R[:,0]));best=(J[s],K[s],R[s,0])
    return best
def full(o,a,b):j,k,_=sheet(o,a,b);y=np.zeros(len(o.F),int);y[j]=k;return y
def draw(o,a,b,learn,blocks,per,seed,hop=None,where=1):# the logarithm of how many histories there are with the sheet drawn to its m-th wall
    j,k,r=sheet(o,a,b,where=where);hop=hop or max(8,len(j)//4);f=f'{TMP}/s{os.getpid()}_{seed}.bin'
    with open(f,'wb') as h:
        np.array([len(o.E),len(o.F),len(j),learn,blocks,per,hop,seed],np.int64).tofile(h)
        for x in(o.e,o.s,o.n,j,k):np.asarray(x).astype(np.int32).tofile(h)
    p=subprocess.run([SWEEP,f],capture_output=True,text=True);os.remove(f);assert p.returncode==0,p.stderr;A=np.array([[float(x) for x in l.split()] for l in p.stdout.splitlines()]).reshape(blocks,3,-1);left,tr=p.stderr.split()
    def logs(A):v,u,d=A.sum(0);return np.r_[0,np.cumsum(np.log(u[:-1]/v[:-1])-np.log(d[1:]/v[1:]))]
    G=logs(A);J=np.array([logs(np.delete(A,i,0)) for i in range(blocks)]);return G,((blocks-1)*((J-J.mean(0))**2).mean(0))**.5,r,int(tr)
def both(o,ks):# as counted.waves, but for each wave the three ways of a field that closes, and the three ways of one that does not
    n=len(o.Q);e=o.Q[:,1:]-o.Q[:,:1];g=np.linalg.inv(e).transpose(0,2,1);g=np.concatenate([-g.sum(1,keepdims=True),g],1);vol=abs(np.linalg.det(e))/24;x=o.Q.mean(1);W=np.zeros((n,10,4,4));out=[]
    for i in range(10):
        a,b,d=[g[np.arange(n),o.S[:,i,r]] for r in range(3)];u=lambda p,q:p[:,:,None]*q[:,None]-q[:,:,None]*p[:,None];W[:,i]=.4*(u(b,d)+u(d,a)+u(a,b))
    for m in ks:
        k=2*np.pi*np.array(m)/o.box;q=k/np.linalg.norm(k);B=np.linalg.svd(q[None])[2][1:]
        for P in [np.outer(q,p) for p in B]+[np.outer(B[r],B[s]) for r,s in((0,1),(0,2),(1,2))]:
            amp=np.einsum('ncab,ab->nc',W,P)*vol[:,None]
            for fn in(np.cos,np.sin):y=np.zeros(len(o.F));np.add.at(y,o.I,amp*fn(x@k)[:,None]);out.append(y*2**.5)
    return np.array(out)/o.box.prod()**.5
SEEN=dict(chance=2.9581123125112994,rows=2.690743014682046)# how much more long ripples tremble than those of a field without steps, from counted.json. Nothing is fitted here
def job(a):
    t=time.time();kind,N,seed=a[1:4];o=make(kind,N,seed)
    if a[0]=='flux':
        A,B,where,per=a[4:];G,e,r,tr=draw(o,A,B,200000,20,per,seed+where,where=where);return dict(what='flux',kind=kind,places=N,seed=seed,plane=[A,B],where=where,walls=len(r),log=float(G[-1]),error=float(e[-1]),least=float(least(o,2*full(o,A,B))),there_and_back=tr,way=[float(x) for x in G],way_error=[float(x) for x in e],at=[float(x) for x in r/o.box[0]],seconds=round(time.time()-t))
    z,per=a[4:];w=both(o,c.SMALL);coin=(w**2).sum(1).reshape(4,2,6).mean((0,2));r,acc,n=run(o,w,1,z,400,10,per,seed);m=r[:,:-1].reshape(10,4,2,6).mean((1,3));q=1-(m[:,1]/coin[1])/(m[:,0]/coin[0]);return dict(what='matter',kind=kind,places=N,seed=seed,step=z,closes=float(m[:,0].mean()),does_not=float(m[:,1].mean()),coins=coin.tolist(),gap=float(1-(m[:,1].mean()/coin[1])/(m[:,0].mean()/coin[0])),error=float(q.std()/3),occupied=float(r[:,-1].mean()),seconds=round(time.time()-t))
PLANES=[(0,1),(2,3),(0,2),(1,3)]
JOBS=[('matter','chance',2000,52000+i,z,150) for i in range(3) for z in(1.,.3)]+[('flux','chance',200,51200+i,*PLANES[i],1,30000) for i in range(4)]+[('flux','chance',100,51100+i,*PLANES[i],1,20000) for i in range(4)]+[('flux','chance',100,51100,0,1,2,20000)]+[('flux','rows',256,51256,*PLANES[i],1,15000) for i in(0,1)]+[('flux','rows',81,51081,*PLANES[i],1,20000) for i in(0,1)]+[('matter','chance',200,50200+i,z,1200) for i in range(3) for z in(1.,.3)]
if __name__=='__main__' and ARG14[1:]==['check']:
    o=six();w=np.random.default_rng(3).normal(size=(6,20));Z=((np.arange(1<<20)[:,None]>>np.arange(20))&1).astype(np.int8)*2-1;C=np.zeros((15,20),np.int8)
    for i in range(15):C[i,o.P[i]]=o.ps[i]
    J=(Z@C.T)//2;ok=abs(J).max(1)<=1
    for q in o.cp:ok&=(J[:,q]!=0).sum(1)<=2
    G=Z[ok].astype(float);L=(J[ok]!=0).sum(1)
    for z in(1.,.5):r,a,n=run(o,w,1,z,2000,40,20000,5);p=z**L;p/=p.sum();ex=np.r_[((G@w.T)**2*p[:,None]).sum(0),(L*p).sum()/15];print('step counts',z,'ways',len(G),'occupied, all cases %.5f, sampled %.5f'%(ex[-1],r[:,-1].mean()),'worst miss in errors %.1f'%abs((r.mean(0)-ex)/(r.std(0)/40**.5)).max())
if __name__=='__main__' and ARG14[1:]==['run']:
    from multiprocessing import Pool
    R=[]
    with Pool(4) as p:
        for x in p.imap_unordered(job,JOBS,chunksize=1):R.append(x);print(x['what'],x['kind'],x['places'],x['seconds'],flush=True);json.dump(R,open(f'{HERE}/balance_runs.json','w'),indent=1)
    print('all done')
if __name__=='__main__' and ARG14[1:]==['score']:
    R=json.load(open(f'{HERE}/balance_runs.json'));O={}
    for k in SEEN:
        q=[(x['log']/(-x['least']/2/SEEN[k]),x['error']/(x['least']/2/SEEN[k])) for x in R if x['what']=='flux' and x['kind']==k];v=np.array(q);m=v[:,0].mean();s=max(v[:,0].std(ddof=1)/len(v)**.5,(v[:,1]**2).sum()**.5/len(v));O[k]=dict(found_over_foretold=float(m),error=float(s),each=[[float(y) for y in x] for x in q],verdict='yes' if abs(m-1)<=.1 and s<=.05 else 'no' if abs(m-1)>=.2 and abs(m-1)>=3*s else 'not decided')
    M={}
    for z in(1.,.3):
        g={N:[x['gap'] for x in R if x['what']=='matter' and x['step']==z and x['places']==N] for N in(200,2000)};k=float(np.mean(g[2000])/np.mean(g[200]));M[str(z)]=dict(gaps=g,kept=k,occupied=float(np.mean([x['occupied'] for x in R if x['what']=='matter' and x['step']==z])),verdict='reaches afar' if k>.8 else 'is lost' if k<.5 else 'not decided')
    json.dump(dict(same_strength_with_flux=O,far_force_with_matter=M),open(f'{HERE}/balance.json','w'),indent=1);print(open(f'{HERE}/balance.json').read())
