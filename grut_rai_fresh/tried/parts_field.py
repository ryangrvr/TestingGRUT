"""Does matter on the parts stay light in the moving field of the signed quantity, at the strength of two answers? The field lives on the contacts, smooth, with the plain weight of light (Whitney), so its strength needs no calibration.
python parts_field.py run     writes parts_field_runs.json
python parts_field.py score   once; writes parts_field.json"""
import sys;A=list(sys.argv);sys.argv=['x','n'];import parts as P;np,la,sl=P.np,P.la,P.sl
import json,time,os
HERE=os.path.dirname(os.path.abspath(__file__));TWO=.4645
def net(N,seed):n=sl.net(N,np.full(4,N**.25),seed);return P.Parts(n.X,n.box,n)
def light_modes(o,M):# how the field trembles: all patterns on the contacts that turn about some wall
    d=np.zeros((o.n[2],o.n[1]));r=np.arange(o.T)
    for a,f in enumerate(P.SUB[2]):
        for k in range(3):h=tuple(x for x in f if x!=f[k]);j=P.SUB[1].index(h);u1=o.one[2][:,a];np.add.at(d,(o.idx[2][u1,a],o.idx[1][u1,j]),((-1)**k*o.sg[2][:,a]*o.sg[1][:,j])[u1])
    H=np.zeros((o.n[2],)*2);I=o.idx[2];np.add.at(H,(I[:,:,None],I[:,None]),M[2]);w,u=la.eigh(d.T@H@d);k=w>1e-9*w.max();return u[:,k]/w[k]**.5
def blocks(o,M,th):# the same rule as in parts.py, one kind of part at a time
    r=np.arange(o.T);W=np.ones((o.T,5,5),complex)
    for i in range(5):
        for j in range(5):
            if i!=j:W[:,i,j]=np.exp(1j*th[o.edge[:,i,j]]*o.es[:,i,j])
    L=[]
    for p in range(5):b=o.base[p];u=W[r[:,None],0,b];K=M[p]*u.conj()[:,:,None]*u[:,None];I=o.idx[p];H=np.zeros((o.n[p],)*2,complex);np.add.at(H,(I[:,:,None],I[:,None]),K);L.append(la.cholesky(H,lower=True))
    X={}
    for p in range(4):
        d=np.zeros((o.n[p+1],o.n[p]),complex)
        for a,f in enumerate(P.SUB[p+1]):
            for k in range(p+2):h=tuple(x for x in f if x!=f[k]);j=P.SUB[p].index(h);u1=o.one[p+1][:,a];np.add.at(d,(o.idx[p+1][u1,a],o.idx[p][u1,j]),((-1)**k*o.sg[p+1][:,a]*o.sg[p][:,j]*W[r,o.base[p+1][:,a],o.base[p][:,j]])[u1])
        X[p]=la.solve_triangular(L[p],(L[p+1].conj().T@d).conj().T,lower=True).conj().T
    Z=lambda i,j:np.zeros((o.n[i],o.n[j]));return np.block([[X[0],X[1].conj().T,Z(1,4)],[Z(3,0),X[2],X[3].conj().T]])
def lowest(R,k=8):h=R.conj().T@R;w=la.eigh(h,eigvals_only=True,subset_by_index=(0,k-1));return np.sqrt(np.maximum(w,0))
def job(a):
    N,al,s=a;t=time.time();o=net(N,6200+N);M=o.mass();g=np.random.default_rng(91000+s);c=2*np.pi*g.random(4)/o.box;th=np.zeros(o.n[1])
    if al:B=light_modes(o,M);th=B@g.normal(size=B.shape[1])*(4*np.pi*al)**.5
    q=lowest(blocks(o,M,th+o.vec@c));z=np.linalg.norm(2*np.pi*np.minimum(c*o.box/2/np.pi,1-c*o.box/2/np.pi)/o.box);return dict(places=N,strength=al,draw=s,costs=[float(x) for x in q],calm=float(z),seconds=round(time.time()-t))
JOBS=[(32,TWO,5000+s) for s in range(12)]+[(32,.1,5100+s) for s in range(6)]+[(16,TWO,5200+s) for s in range(16)]+[(8,TWO,5300+s) for s in range(24)]+[(8,.1,5400+s) for s in range(12)]
if __name__=='__main__' and A[1:]==['pilot']:
    o=net(8,6208);M=o.mass();c=np.array([.4,.2,-.3,.1]);x=lowest(blocks(o,M,o.vec@c));y=la.svdvals(o.rule(M,c))[::-1][:8];print('two ways to the same costs differ by %.0e'%abs(x-y).max());g=np.random.default_rng(2);chi=g.normal(size=o.n[0]);B=light_modes(o,M);th=B@g.normal(size=B.shape[1])*2.4;gr=np.zeros(o.n[1]);dd={}
    for a,(i,j) in enumerate(P.SUB[1]):gr[o.idx[1][:,a]]=(chi[o.V[:,j]]-chi[o.V[:,i]])*o.es[:,i,j]
    print('only names changed: costs move by %.0e'%abs(lowest(blocks(o,M,th))-lowest(blocks(o,M,th+gr))).max())
    for a in((8,0.,1),(8,TWO,1),(8,TWO,2),(8,.1,1),(16,TWO,1)):r=job(a);print(a,'costs',np.round(r['costs'],3),'calm %.3f'%r['calm'],r['seconds'],'s',flush=True)
if __name__=='__main__' and A[1:]==['run']:
    from multiprocessing import Pool
    R=[]
    with Pool(2) as p:
        for x in p.imap_unordered(job,JOBS,chunksize=1):R.append(x);json.dump(R,open(HERE+'/parts_field_runs.json','w'),indent=1)
    print('all done')
if __name__=='__main__' and A[1:]==['score']:
    R=json.load(open(HERE+'/parts_field_runs.json'));O={}
    for al in(TWO,.1):
        q={N:np.array([np.mean(x['costs'])/x['calm'] for x in R if x['places']==N and x['strength']==al]) for N in(8,16,32)};q={N:v for N,v in q.items() if len(v)};m={N:v.mean() for N,v in q.items()};e={N:v.std(ddof=1)/len(v)**.5/m[N] for N,v in q.items()};p=.25+np.log(m[8]/m[32])/np.log(4);pe=float(np.hypot(e[8],e[32])/np.log(4))
        O[str(al)]=dict(over_calm={str(k):float(v) for k,v in m.items()},power=float(p),error=pe,verdict='light' if .12<=p<=.5 else 'made heavy by the force' if p>.75 else 'never light' if p<.08 else 'not decided')
    json.dump(O,open(HERE+'/parts_field.json','w'),indent=1);print(json.dumps(O,indent=1))
