"""As own_price.py, on nets by chance in a calm closed box, where the smooth rule for ends has a light state. How much does a round of matter about one wall count against no matter there, for walls with k cells around them?  python own_price_net.py   writes own_price_net.json, for the depth 1. With DEPTH=6 in front, own_price_net_6.json: the depth at which ends are light also in a moving field"""
import sys,os,json,time
sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import balance as b,stay_light as sl;np=b.np
from scipy.linalg import eigh
N,NETS,N,NETS,DRAWS,DEPTH=8,(6101,6102,6103,6104),int(os.environ.get('DRAWS',60)),float(os.environ.get('DEPTH',1))
def weight(A,n):# log det of (1 + the direction of A)/2. Turned by the hands A is its own mirror, and then the half of its states above nought is enough
    g=np.tile(np.diag(sl.G5).real,n);H=g[:,None]*A;e,u=eigh((H+H.conj().T)/2,driver='evr',subset_by_value=(0,np.inf),check_finite=False);p=np.nonzero(g>0)[0]
    if u.shape[1]!=len(p):return -np.inf# another number of light states: the weight is nought
    return 2*np.linalg.slogdet(u[p])[1]
def job(a):
    seed,part=a;box=np.full(4,N**.25);X=np.random.default_rng(seed).random((N,4))*box;o=sl.Net(X,box);o.shape(o.s0);n=len(o.V);w=np.repeat(o.vol,4)**-.5;L=o.law().toarray()*w[:,None]*w[None];m=len(o.i);I=[np.nonzero((o.i==x)|(o.j==x))[0] for x in range(n)]
    # rounds of cells about a wall: follow the wall from piece to piece
    W={}
    for c in range(n):
        for t in b.it.combinations(range(5),3):W[(c,t)]=[]
    for p,(c1,i1,c2,i2,co1,co2,_) in enumerate(o.P):
        for t in b.it.combinations(range(4),3):
            u=tuple(sorted(co1[x] for x in t));v=tuple(sorted(co2[x] for x in t));W[(c1,u)].append((p,1,(c2,v)));W[(c2,v)].append((p,-1,(c1,u)))
    done=set();R=[]
    for s in W:
        if s in done:continue
        x=s;q=[];last=None
        while True:
            done.add(x);p,sg,y=[z for z in W[x] if z[0]!=last or (len(W[x])==2 and W[x][0][0]==W[x][1][0])][0];q.append((p,sg));last=p;x=y
            if x==s:break
        R.append(q)
    M=np.zeros((len(R),m))
    for r,q in enumerate(R):
        for p,sg in q:M[r,p]+=sg
    k=np.array([len(q) for q in R]);g=np.random.default_rng(1000*seed+part);S=[];D=[];ii,jj=o.i,o.j
    multi={}
    for p in range(m):multi.setdefault((ii[p],jj[p]),[]).append(p)
    # the hop through each piece by itself, so that each can get its own turn
    G=np.einsum('ca,aij->cij',o.A,sl.GA);one=o.a[:,None,None]*np.eye(4);h1=-(one-G)/2@o.U;h2=-o.U.conj().transpose(0,2,1)@(one+G)/2;v=o.vol**-.5;f=v[ii]*v[jj];h1=h1*f[:,None,None];h2=h2*f[:,None,None];base=np.repeat(o.S/2/o.vol,4)
    for _ in range(DRAWS):
        ph=g.uniform(0,2*np.pi,m);A=np.zeros((n,4,n,4),complex);np.add.at(A,(ii,slice(None),jj),h1*np.exp(1j*ph)[:,None,None]);np.add.at(A,(jj,slice(None),ii),h2*np.exp(-1j*ph)[:,None,None]);A=A.reshape(4*n,4*n)+np.diag(base)-DEPTH*np.eye(4*n)
        if _==0:u,s,vh=np.linalg.svd(A);l2=np.linalg.slogdet((np.eye(4*n)+u@vh)/2)[1];l1=weight(A,n);assert abs(l1-l2)<1e-6*abs(l2) or l1==-np.inf,(l1,l2);chk=np.zeros((n,4,n,4),complex);np.add.at(chk,(ii,slice(None),jj),h1);np.add.at(chk,(jj,slice(None),ii),h2);assert abs(chk.reshape(4*n,4*n)+np.diag(base)-L).max()<1e-9
        l=weight(A,n);S.append(l);D.append([np.cos(M[k==q]@ph).mean() for q in(3,4,5,6,7)])
    return seed,np.array(S),np.array(D),[int((k==q).sum()) for q in(3,4,5,6,7)],n
if __name__=='__main__':
    from multiprocessing import Pool
    t=time.time()
    with Pool(4) as p:Q=p.map(job,[(s,x) for s in NETS for x in range(4)],chunksize=1)
    out={}
    for i,q in enumerate((3,4,5,6,7)):
        r=[]
        for s in NETS:
            l=np.concatenate([x[1] for x in Q if x[0]==s]);d=np.concatenate([x[2] for x in Q if x[0]==s])[:,i];w=np.exp(l-l.max());v=[(np.delete(w,j)@np.delete(d,j))/np.delete(w,j).sum() for j in range(len(w))];r.append((w@d/w.sum(),((len(w)-1)*np.var(v))**.5,1/(w/w.sum()).__pow__(2).sum()/len(w)))
        r=np.array(r);W=1/r[:,1]**2;m=(r[:,0]*W).sum()/W.sum();e=W.sum()**-.5;out[q]=dict(round=float(m),error=float(e),per_step=float(abs(m)**(1/q)),each=r[:,0].tolist());print('walls with',q,'cells around: a round counts %.4f +- %.4f, per step %.3f'%(m,e,abs(m)**(1/q)),'| share of draws that count %.2f'%r[:,2].mean(),'walls',[x[3][i] for x in Q[::4]])
    json.dump(out,open(f'{HERE}/own_price_net{"" if DEPTH==1 else "_%g"%DEPTH}.json','w'),indent=1);print('%.0fs'%(time.time()-t))
