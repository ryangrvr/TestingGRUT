"""Give and receive on every wall of a net in four dimensions. Is there light from afar, and how strong is its force? No number is put in. For WHAT_IS_PASSED_ON.md, section 6.
python counted.py check    the sampler against all cases in the smallest closed world
python counted.py run      the frozen test; writes counted_runs.json
python counted.py score    once; writes counted.json
(first: g++ -O3 -o counted counted.cpp, or say with COUNTED where it is)"""
import sys,os,json,time,subprocess,itertools as it
ARG13=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu,LinearOperator,cg
import stay_light as sl
TMP=os.environ.get('TMPDIR','/tmp');EXE=os.environ.get('COUNTED','./counted')
class Walls:# the walls of a net, each with its three edges, told apart by an order of the places
    def __init__(o,V,Z,rank):
        o.V,o.Z=V,Z;n=len(V);R=rank[V];T=[];S=[];o.order=np.argsort(R*10**9+((Z+30)*np.array([61**3,61**2,61,1])).sum(-1),1)
        for t in it.combinations(range(5),3):
            t=np.array(t);v=V[:,t];z=Z[:,t];r=R[:,t];key=r*10**9+((z+30)*np.array([61**3,61**2,61,1])).sum(-1);k=np.argsort(key,1);i=np.arange(n)[:,None];v=v[i,k];z=z[i,k];z0=z-z[:,:1];T.append(np.concatenate([v,z0[:,1],z0[:,2]],1));S.append(t[k])
        o.F,I=np.unique(np.concatenate(T),axis=0,return_inverse=True);o.I=I.reshape(10,n).T;o.S=np.stack(S,1);f=o.F;e=lambda a,b,za,zb:np.column_stack([f[:,a],f[:,b],zb-za]);O=np.zeros((len(f),4),int);z1,z2=f[:,3:7],f[:,7:11]
        A=np.concatenate([e(0,1,O,z1),e(1,2,z1,z2),e(0,2,O,z2)]);o.E,J=np.unique(A,axis=0,return_inverse=True);o.e=J.reshape(3,-1).T;o.s=np.tile([1,1,-1],(len(f),1));o.n=np.ones(len(f),int)# every edge carries one: then each wall gives or receives one
        o.d=sp.csr_matrix((o.s.ravel().astype(float),(np.repeat(np.arange(len(f)),3),o.e.ravel())),(len(f),len(o.E)))
def balanced(o,n):# does every piece give as much as it receives?
    c3=[frozenset(t) for t in it.combinations(range(5),3)];i=np.arange(len(o.V));w=0
    for q in it.combinations(range(5),4):
        s=0
        for j in range(4):t=o.order[:,[x for y,x in enumerate(q) if y!=j]];k=np.array([c3.index(frozenset(map(int,u))) for u in t]);s=s+(-1)**j*n[o.I[i,k]]
        w=max(w,abs(s).max())
    return w==0 and abs(n).min()==1==abs(n).max()
def waves(o,Q,box,ks):# for each wave and each of its three ways to swing (and two phases): how much every wall adds
    n=len(Q);e=Q[:,1:]-Q[:,:1];g=np.linalg.inv(e).transpose(0,2,1);g=np.concatenate([-g.sum(1,keepdims=True),g],1);vol=abs(np.linalg.det(e))/24;x=Q.mean(1);W=np.zeros((n,10,4,4))
    for c in range(10):
        a,b,d=[g[np.arange(n),o.S[:,c,i]] for i in range(3)];u=lambda p,q:p[:,:,None]*q[:,None]-q[:,:,None]*p[:,None];W[:,c]=.4*(u(b,d)+u(d,a)+u(a,b))
    out=[]
    for m in ks:
        k=2*np.pi*np.array(m)/box;q=k/np.linalg.norm(k);B=np.linalg.svd(q[None])[2][1:]
        for p in B:
            P=np.outer(q,p);amp=np.einsum('ncab,ab->nc',W,P)*vol[:,None]
            for fn in(np.cos,np.sin):y=np.zeros(len(o.F));np.add.at(y,o.I,amp*fn(x@k)[:,None]);out.append(y*2**.5)
    return np.array(out)/box.prod()**.5# so that the mean square is the strength at which the field trembles, one over e squared
def even(o,w):# the same for a field without steps: all that closes, each wall trembling by one
    A=(o.d.T@o.d).tocsc();r=np.zeros(len(w))
    for i,y in enumerate(w):b=o.d.T@y;s,info=cg(A,b,rtol=1e-10,maxiter=4000);assert info==0;r[i]=b@s
    return r
def simulate(o,w,warm,blocks,per,seed,n=None):
    f=f'{TMP}/c{os.getpid()}_{seed}.bin'
    with open(f,'wb') as h:np.array([len(o.E),len(o.F),len(w),warm,blocks,per,seed],np.int64).tofile(h);o.e.astype(np.int32).tofile(h);o.s.astype(np.int32).tofile(h);(o.n if n is None else n).astype(np.int32).tofile(h);w.astype(float).tofile(h)
    p=subprocess.run([EXE,f,f+'.n'],capture_output=True,text=True,check=True);m=np.fromfile(f+'.n',np.int32);os.remove(f);os.remove(f+'.n');return np.array([[float(x) for x in l.split()] for l in p.stdout.splitlines()]),float(p.stderr),m
SMALL=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)];TWICE=[tuple(2*x for x in m) for m in SMALL]
def strength(s):return 4/(4*np.pi*s)# the smallest charge is a piece that gives three times and receives once: two units
def job(a):
    kind,N,seed=a;t=time.time();g=np.random.default_rng(seed)
    if kind=='chance':box=np.full(4,N**.25);X=g.random((N,4))*box;V,Z=sl.st.closed_box(X,box,2.6)
    else:
        m=round(N**.25);box=np.full(4,float(m));C=np.array(list(it.product(range(m),repeat=4)));X=C.astype(float);V=[];Z=[]
        for p in it.permutations(range(4)):
            q=C.copy();v=[np.ravel_multi_index(tuple((q%m).T),(m,)*4)];z=[q//m]
            for b in p:q=q.copy();q[:,b]+=1;v.append(np.ravel_multi_index(tuple((q%m).T),(m,)*4));z.append(q//m)
            V.append(np.stack(v,1));Z.append(np.stack(z,1))
        V=np.concatenate(V);Z=np.concatenate(Z)
    o=Walls(V,Z,g.permutation(N));w=waves(o,X[V]+Z*box,box,SMALL+TWICE);e=even(o,w).reshape(8,6).mean(1);r,acc,n=simulate(o,w,4000,10,1200,seed);assert balanced(o,o.n) and balanced(o,n)
    m=r.reshape(10,8,6).mean((0,2));return dict(kind=kind,places=N,seed=seed,even=[float(e[:4].mean()),float(e[4:].mean())],steps=[float(m[:4].mean()),float(m[4:].mean())],error=[float(r.reshape(10,8,6)[:,k].mean((1,2)).std()/3) for k in(slice(0,4),slice(4,8))],flips=acc,seconds=round(time.time()-t))
if __name__=='__main__' and ARG13[1:]==['check']:# all ways in the closed world of six cells, against the sampler
    V=np.array([[v for v in range(6) if v!=c] for c in range(6)]);o=Walls(V,np.zeros((6,5,4),int),np.arange(6));Z=((np.arange(1<<20)[:,None]>>np.arange(20))&1).astype(np.int8)*2-1;pid={}
    f=o.F[:,:3];C=[]
    for q in it.combinations(range(6),4):
        r=np.zeros(20,int)
        for i in range(4):t=[x for j,x in enumerate(q) if j!=i];r[[tuple(x) for x in f].index(tuple(t))]=(-1)**i
        C.append(r)
    ok=Z[(Z@np.array(C).T.astype(np.int8)==0).all(1)].astype(float);w=np.random.default_rng(3).normal(size=(12,20));ex=((ok@w.T)**2).mean(0);r,a,_=simulate(o,w,1000,40,50000,5);print('ways in all',len(ok),'| worst miss in errors %.1f'%abs((r.mean(0)-ex)/(r.std(0)/40**.5)).max(),'| exact',np.round(ex[:4],3),'sampled',np.round(r.mean(0)[:4],3))
if __name__=='__main__' and ARG13[1:]==['run']:
    from multiprocessing import Pool
    J=[('chance',N,7000+N+i) for N in(2400,800,200) for i in range(4)]+[('rows',N,9000+N) for N in(2401,625,256)];R=[]
    with Pool(int(os.environ.get('CORES',3))) as p:
        for x in p.imap_unordered(job,J):R.append(x);print(x,flush=True);json.dump(R,open(f'{HERE}/counted_runs.json','w'),indent=1)
    print('all done')
if __name__=='__main__' and ARG13[1:]==['score']:
    R=json.load(open(f'{HERE}/counted_runs.json'));share=lambda k,N:[x['steps'][0]/x['even'][0] for x in R if x['kind']==k and x['places']==N];A={k:[np.mean(share(k,N)) for N in S] for k,S in(('chance',(200,800,2400)),('rows',(256,625,2401)))};keep={k:float(v[2]/v[0]) for k,v in A.items()}
    s={k:[x['steps'][0]/x['even'][0]*(4*x['even'][0]-x['even'][1])/3 for x in R if x['kind']==k and x['places']==N] for k,N in(('chance',2400),('rows',2401))};a={k:float(strength(np.mean(v))) for k,v in s.items()};er=float(np.std(s['chance'],ddof=1)/2/np.mean(s['chance'])*a['chance'])
    V=dict(reaches_afar={k:'yes' if v>.8 else 'no' if v<.5 else 'not decided' for k,v in keep.items()});V['strength_as_seen']='not asked' if V['reaches_afar']['chance']!='yes' else 'yes' if .5<=a['chance']*105<=2 else 'no'
    json.dump(dict(verdicts=V,kept=keep,share={k:[float(x) for x in v] for k,v in A.items()},strength=a,strength_error_chance=er,times_too_strong_at_the_cell=a['chance']*105,after_the_known_matter=1/(1/a['chance']+137.04-105)),open(f'{HERE}/counted.json','w'),indent=1);print(open(f'{HERE}/counted.json').read())
