"""The cheapest field in which left and right light states no longer match, and with it the mass of a charged end. For AGAINST_NATURE.md.
python least_cost.py check    what is known exactly
python least_cost.py run      the numbers for the rule; writes least_cost_runs.json
python least_cost.py score    once; writes least_cost.json"""
import sys,os,json,time
ARG17=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import coexist as c;np,sp=c.np,c.sp
from scipy.sparse.linalg import splu,eigsh,LinearOperator
from scipy.optimize import nnls
class Search:
    def __init__(o,w,rho):
        o.w,o.rho=w,rho;o.unit=1/(8*np.pi*w.even);n=w.m;o.M=(w.F.T@w.F+1e-7*sp.eye(n)).tocsc();o.lu=splu(o.M);o.L=w.D@(np.eye(4)*2*np.pi/w.box)# the constant part costs nothing
    def cost(o,th):F=w_(o.w.F@th);return o.unit*(F@F)
    def near(o,th,k=6):# the states of the turned rule nearest to nought, how each moves with each turn, and whether the numbers of left and right differ by an odd number
        H=o.w.sparse(th,o.rho).tocsc();lu=splu(H,permc_spec='MMD_AT_PLUS_A',options=dict(SymmetricMode=True),diag_pivot_thresh=.1);e,v=eigsh(LinearOperator(H.shape,matvec=lu.solve,dtype=complex),k,which='LM',tol=1e-6);e=1/e;q=[]
        for a in range(k):u=v[:,a].reshape(-1,4);l=(o.w.g5*v[:,a]).reshape(-1,4).conj();q.append((2j*np.einsum('pa,pab,pb->p',l[o.w.i],o.w.h1,u[o.w.j])*np.exp(1j*th)).real)
        d=lu.U.diagonal();s=np.prod(d/abs(d))*parity(lu.perm_r)*parity(lu.perm_c);assert abs(s.imag)<1e-6;return e,np.array(q),s.real<0
    def least(o,th,steps=70,edge=.01):# from a field in which left and right do not match, always down in cost, never across to where they match
        e,g,odd=o.near(th);assert odd;big=.5;hist=[]
        for s in range(steps):
            k=np.round(o.w.F@th/2/np.pi);rest=o.lu.solve(o.w.F.T@(2*np.pi*k));use=np.argsort(abs(e))[:4];si=np.sign(e[use]);G=g[use]*si[:,None];U=np.array([o.lu.solve(x) for x in G]);hh=G@o.L;Q=G@U.T+.02*hh@hh.T;b=edge-abs(e[use])-G@(rest-th);mu,_=nnls(np.vstack([np.linalg.cholesky(Q+1e-9*np.eye(4)).T,np.zeros((1,4))]),np.r_[np.linalg.solve(np.linalg.cholesky(Q+1e-9*np.eye(4)),b),0]);new=rest+mu@U+.02*o.L@(hh.T@mu);d=new-th
            m=max(abs(o.w.F@d).max(),1e-9);f=min(1.,big/m)
            while True:
                x=th+f*d;e1,g1,odd=o.near(x)
                if odd:break
                f/=2;big=max(big/2,.01)
                if f<1e-4:break
            if not odd:break
            th,e,g=x,e1,g1;big=min(.6,big*1.3);hist.append(o.cost(th))
            if s>12 and abs(hist[-1]-hist[-6])<2e-3*hist[-1]:break
        return th,hist[-1],float(abs(e).min()),len(hist)
def parity(p):# of an order: even or odd
    seen=np.zeros(len(p),bool);r=1
    for i in range(len(p)):
        n=0
        while not seen[i]:seen[i]=True;i=p[i];n+=1
        if n and n%2==0:r=-r
    return r
def w_(x):return x-2*np.pi*np.round(x/2/np.pi)
def index(w,th,rho):e=np.linalg.eigvalsh(w.rule(th)-rho*np.diag(w.g5));return int((e>0).sum())-2*w.n
def flux(w):# one unit of flux through each of two planes that share no direction
    x=w.x;b=w.box;A=np.zeros(w.m);X=x-w.D/2;Y=x+w.D/2
    for a,d in((0,1),(2,3)):# the field grows along a and points along d, with a seam where a closes
        xa,ya=X[:,a]%b[a],Y[:,a];wr=np.floor(Y[:,a]/b[a])-np.floor(X[:,a]/b[a]);A+=2*np.pi/b[a]/b[d]*(xa+w.D[:,a]/2)*w.D[:,d]-2*np.pi/b[d]*wr*(X[:,d]%b[d]+w.D[:,d])
    return A
SETS=[('rows',(2,)*4,4.),('rows',(2,)*4,6.),('rows',(3,)*4,4.),('rows',(3,)*4,6.)]+[('chance',(b,)*4,r) for b in(12**.25,14**.25,16**.25) for r in(6.,9.)]
def job(a):
    t=time.time();kind,box,rho,s=a;w=c.world(kind,box);o=Search(w,rho);g=np.random.default_rng(81000+s)
    for n in range(400 if w.n<700 else 60):# a rough field in which they do not match
        th=w.field(1.5+.01*n,g)
        if o.near(th)[2]:break
    try:th,S,e,n=o.least(th)
    except Exception as x:return dict(kind=kind,box=list(box),depth=rho,start=s,cost=None,why=repr(x)[:80])
    F=abs(w_(w.F@th));return dict(kind=kind,box=list(box),depth=rho,start=s,cost=float(S),at_nought=float(e),steps=n,largest_turn=float(F.max()),walls_that_carry=float((F**2).sum()**2/(F**4).sum()),seconds=round(time.time()-t))
if __name__=='__main__' and ARG17[1:]==['check']:
    for kind,box in(('rows',(2,)*4),('rows',(3,)*4),('chance',(2.2,)*4)):
        w=c.world(kind,box);o=Search(w,4.);th=flux(w);k=np.round(w.F@th/2/np.pi);th=o.lu.solve(w.F.T@(2*np.pi*k))+0;print(kind,round(np.prod(box)),'flux through two planes costs %.4f, pi is %.4f'%(o.cost(th),np.pi),'| largest turn %.2f'%abs(w_(w.F@th)).max(),end=' ')
        if w.n<700:print('left less right at depths 4 6 9:',[index(w,th,r) for r in(4.,6.,9.)],end='')
        g=np.random.default_rng(1);x=w.field(.3,g);e,q,odd=o.near(x);p=g.normal(size=w.m)*1e-4;z=lambda y:np.sort(o.near(y)[0]);a=np.argsort(e);print('| odd there',o.near(th)[2],'and without flux',o.near(x)[2],'| slopes %s by steps %s'%(np.round((q[a]@p*1e4)[2:4],5),np.round(((z(x+p)-z(x-p))/2*1e4)[2:4],5)))
STARTS=lambda box:3 if round(np.prod(box))==81 else 10
if __name__=='__main__' and ARG17[1:]==['run']:
    from multiprocessing import Pool
    J=[(k,b,r,s) for k,b,r in SETS for s in range(STARTS(b))];J.sort(key=lambda a:-np.prod(a[1]))
    for a in J:c.world(a[0],a[1])
    R=[]
    with Pool(4) as p:
        for x in p.imap_unordered(job,J,chunksize=1):
            R.append(x);json.dump(R,open(f'{HERE}/least_cost_runs.json','w'),indent=1)
            if len(R)%10==0:print(len(R),'of',len(J),flush=True)
    print('all done')
if __name__=='__main__' and ARG17[1:]==['score']:
    R=json.load(open(f'{HERE}/least_cost_runs.json'));O=[]
    for kind,box,rho in SETS:
        q=[x for x in R if x['kind']==kind and x['box']==list(box) and x['depth']==rho];v=sorted(x['cost'] for x in q if x['cost']);O.append(dict(kind=kind,places=round(np.prod(box)),depth=rho,starts=len(q),found=len(v),c=v[0] if v else None,next=v[1:4]))
    C=np.array([x['c'] for x in O if x['c']]);far=float(abs(C/C.mean()-1).max());sp_=float(C.max()/C.min()-1);one=lambda c_,L:(1/c_+2/3/np.pi)*L;rg=[[float(one(x,46)),float(one(x,55))] for x in C];hit=[a<=137.036<=b for a,b in rg];out=[137.036>1.2*b or 137.036<a/1.2 for a,b in rg]
    json.dump(dict(each=O,mean=float(C.mean()),farthest_from_mean=far,largest_over_smallest=sp_+1,law_fixes_it='yes' if far<=.1 else 'no' if sp_>.25 else 'not decided',one_over_alpha=[dict(c=float(x),low=a,middle=float(one(x,51.528)),high=b) for x,(a,b) in zip(C,rg)],verdict='survives' if any(hit) else 'this version is out' if all(out) else 'not decided'),open(f'{HERE}/least_cost.json','w'),indent=1);print(open(f'{HERE}/least_cost.json').read())
