"""Our own matter in the field of the counted quantity. Does it stay light, and does light stay light? For TOGETHER.md.
python coexist.py check    what has to hold exactly
python coexist.py run      the frozen tests; writes coexist_runs.json
python coexist.py score    once; writes coexist.json
python coexist.py again    the two that were not decided, with new draws; writes coexist_again_runs.json
python coexist.py last     once; writes coexist_again.json
python coexist.py third    more draws for the longer wave on nets in rows; writes coexist_third_runs.json
python coexist.py pooled   once, all draws ever made for it; writes coexist_third.json"""
import sys,os,json,time,itertools as it
ARG15=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import balance as b,stay_light as sl
np,sp,cg=b.np,b.sp,b.cg
from scipy.linalg import eigh
EVEN=.2311# how a field without steps trembles at long waves, per unit of its stiffness, on nets by chance
class World:# a calm net by chance in a closed box. The hop of an end through each piece, the walls about which a field can turn, and the field itself
    def __init__(o,box,seed):
        box=np.asarray(box,float)
        if seed:N=round(box.prod());X=np.random.default_rng(seed).random((N,4))*box;n=sl.Net(X,box);o.even=EVEN
        else:n=sl.grid([int(x) for x in box],box);o.even=.2623# in rows
        o.box=box;o.n=len(n.V);o.i,o.j,o.D=n.i,n.j,n.D;o.vol=abs(np.linalg.det(n.Q[:,1:]-n.Q[:,:1]))/24
        # the way out of each cell through each piece, with the size of the piece
        g=np.linalg.inv(n.Q[:,1:]-n.Q[:,:1]).transpose(0,2,1);g=np.concatenate([-g.sum(1,keepdims=True),g],1);A=-4*o.vol[:,None,None]*g;o.A=np.array([A[p[0],p[1]] for p in n.P]);o.a=np.linalg.norm(o.A,axis=1);S=np.zeros(o.n);np.add.at(S,o.i,o.a);np.add.at(S,o.j,o.a)
        G=np.einsum('ca,aij->cij',o.A,sl.GA);one=o.a[:,None,None]*np.eye(4);v=o.vol**-.5;f=(v[o.i]*v[o.j])[:,None,None];o.h1=-(one-G)/2*f;o.h2=-(one+G)/2*f;o.base=np.repeat(S/2/o.vol,4);o.g5=np.tile(np.diag(sl.G5).real,o.n)
        W={}# round each wall from piece to piece
        for p,(c1,i1,c2,i2,co1,co2,_) in enumerate(n.P):
            for t in it.combinations(range(4),3):u=(c1,tuple(sorted(co1[x] for x in t)));w=(c2,tuple(sorted(co2[x] for x in t)));W.setdefault(u,[]).append((p,1,w));W.setdefault(w,[]).append((p,-1,u))
        done=set();r=[];c=[];q=[];k=0;mid=n.Q.mean(1);ctr=[]
        for s in W:
            if s in done:continue
            x=s;last=None
            while True:
                done.add(x);z=[z for z in W[x] if z[0]!=last or W[x][0][0]==W[x][1][0]][0];r.append(k);c.append(z[0]);q.append(z[1]);last=z[0];x=z[2]
                if x==s:break
            k+=1
        o.m=len(o.i);o.F=sp.csr_matrix((q,(r,c)),(k,o.m),dtype=float);o.M=(o.F.T@o.F).tocsr();o.x=mid[o.i]+o.D/2
    def field(o,alpha,g):# a field of this strength, with a constant part drawn evenly
        s=1/(np.pi*alpha*o.even) if alpha else np.inf;th=np.zeros(o.m)
        if alpha:x,i=cg(o.M,o.F.T@g.normal(size=o.F.shape[0]),rtol=1e-7,maxiter=6000);assert i==0;th=x*(4/s)**.5
        return th+o.D@(2*np.pi*g.random(4)/o.box)
    def rule(o,th):# the old rule for ends in this field, turned by the hands
        e=np.exp(1j*th)[:,None,None];A=np.zeros((o.n,4,o.n,4),complex);np.add.at(A,(o.i,slice(None),o.j),o.h1*e);np.add.at(A,(o.j,slice(None),o.i),o.h2*e.conj());A=A.reshape(4*o.n,4*o.n);A[np.arange(4*o.n),np.arange(4*o.n)]+=o.base;H=o.g5[:,None]*A;return H
    def ends(o,H,rho=1.,single=False):# hands kept apart: the costs of the lightest states, and the logarithm of the weight of all histories of matter
        A=H-rho*np.diag(o.g5);w,u=eigh(A.astype(np.complex64) if single else A,driver='evr',subset_by_value=(0,np.inf),check_finite=False,overwrite_a=True);p=np.nonzero(o.g5>0)[0]
        if u.shape[1]!=len(p):return None
        s=np.linalg.svd(u[p].astype(complex),compute_uv=False);return rho*2*np.sort(s)[:12],2*np.log(s).sum(),float(w.min())
    def weight(o,H,rho,single=True):# only the logarithm of the weight, by a shorter way
        A=H-rho*np.diag(o.g5);w,u=eigh(A.astype(np.complex64) if single else A,driver='evr',subset_by_value=(0,np.inf),check_finite=False,overwrite_a=True);p=np.nonzero(o.g5>0)[0];return None if u.shape[1]!=len(p) else 2*float(np.linalg.slogdet(u[p])[1])
    def sparse(o,th,rho):# the same turned rule, kept as a list of what is not nought
        e=np.exp(1j*th)[:,None,None];n=4*o.n;r=np.arange(4);R=lambda c:(4*c[:,None,None]+r[None,:,None]+0*r[None,None]).ravel();C=lambda c:(4*c[:,None,None]+r[None,None]+0*r[None,:,None]).ravel();v=np.concatenate([(o.h1*e).ravel(),(o.h2*e.conj()).ravel(),o.base-rho]);i=np.concatenate([R(o.i),R(o.j),np.arange(n)]);j=np.concatenate([C(o.j),C(o.i),np.arange(n)]);k=abs(v)>1e-14;return sp.csr_matrix((v[k]*o.g5[i[k]],(i[k],j[k])),(n,n))
def cheb(b,d,tol):# one over the root on [d^2, b^2], as a sum of Chebyshev's polynomials
    n=int(b/d*np.log(2/tol)/2)+8;m=2*n;x=np.cos(np.pi*(np.arange(m)+.5)/m);y=(b*b-d*d)/2*x+(b*b+d*d)/2;f=y**-.5;return np.array([2/m*(f@np.cos(np.pi*k*(np.arange(m)+.5)/m)) for k in range(n)])
def lightest(o,H,rho,k=4,d=.25,tol=1e-3,steps=60,seed=0):# the costs of the lightest states with the hands kept apart, for nets too large to take apart. States of the turned rule nearer to nought than d are taken as if they lay at d
    from scipy.sparse.linalg import eigsh
    b=1.02*abs(eigsh(H,1,which='LM',return_eigenvectors=False,tol=1e-3)[0]);c=cheb(b,d,tol);H=H.astype(np.complex64);H2=lambda v:H@(H@v);al,be=2/(b*b-d*d),-(b*b+d*d)/(b*b-d*d);p=np.nonzero(o.g5>0)[0]
    def sign(v):
        t0=v;t1=al*H2(v)+be*v;s=c[0]/2*t0+c[1]*t1
        for q in c[2:]:t0,t1=t1,2*(al*H2(t1)+be*t1)-t0;s=s+q*t1
        return H@s
    def op(x):v=np.zeros(H.shape[0],np.complex64);v[p]=x.ravel();return x.ravel()+sign(v)[p]
    g=np.random.default_rng(seed);q=(g.normal(size=len(p))+1j*g.normal(size=len(p))).astype(np.complex64);Q=[q/np.linalg.norm(q)];A=[];B=[]
    for _ in range(steps):# Lanczos, each new direction set square to all earlier ones
        r=op(Q[-1]);A.append(np.vdot(Q[-1],r).real);V=np.array(Q)
        for _ in range(2):r=r-V.T@(V.conj()@r)
        B.append(np.linalg.norm(r));Q.append(r/B[-1])
    w=np.linalg.eigvalsh(np.diag(A)+np.diag(B[:-1],1)+np.diag(B[:-1],-1))[:k];return rho*(2*np.sort(np.maximum(w,0)))**.5
TWO,THREE=.4645,.2009# the strengths of the counted force with two answers and with three, as published
WORLDS={}
def world(kind,box):
    k=(kind,tuple(box))
    if k not in WORLDS:WORLDS[k]=World(box,0 if kind=='rows' else 6200+round(np.prod(box)))
    return WORLDS[k]
def job(a):
    t=time.time();what,kind,box,al,rho,s=a;o=world(kind,box);g=np.random.default_rng(71000+s);th=o.field(al,g);r=dict(what=what,kind=kind,box=list(box),strength=al,depth=rho,draw=s)
    if what=='matter':# the lightest states
        q=lightest(o,o.sparse(th,rho),rho) if kind=='rows' and np.prod(box)>16 else (lambda e:None if e is None else e[0][:4])(o.ends(o.rule(th),rho,True));r['costs']=None if q is None else [float(x) for x in q]
    else:# a weak wave along the long side, felt by matter only
        V=np.prod(box);k=2*np.pi/box[3];h=(12/k**2/V)**.5;B=h*2**.5*o.D[:,0]*np.cos(k*o.x[:,3])*np.sinc(k*o.D[:,3]/2/np.pi);l=[o.weight(o.rule(x),rho) for x in(th,th+B,th-B)];r.update(wave=float(k),unit=float(.5*h*h*k*k*V),logs=l)
    r['seconds']=round(time.time()-t);return r
JOBS=[('light','rows',(2,2,2,6),TWO,4.,s) for s in range(12)]+[('matter','rows',(4,)*4,al,4.,s) for al in(TWO,THREE,0.) for s in range(12)]+[('light','rows',(2,2,2,4),TWO,4.,s) for s in range(24)]+[('light','chance',(1.7,1.7,1.7,3.4),TWO,6.,s) for s in range(16)]+[('matter','chance',(32**.25,)*4,TWO,6.,s) for s in range(8)]+[('matter','rows',(3,)*4,al,4.,s) for al in(TWO,THREE,0.) for s in range(16)]+[('matter','rows',(L,)*4,TWO,1.,s) for L in(2,3) for s in range(6)]+[('light','rows',(2,)*4,TWO,4.,s) for s in range(24)]+[('light','chance',(1.7,)*4,TWO,6.,s) for s in range(24)]+[('matter','rows',(2,)*4,al,4.,s) for al in(TWO,THREE,0.) for s in range(16)]+[('matter','chance',(8**.25,)*4,TWO,6.,s) for s in range(16)]
if __name__=='__main__' and ARG15[1:]==['check']:
    g=np.random.default_rng(1)
    for kind,box,rho in(('rows',(2,2,2,2),4.),('chance',(8**.25,)*4,6.)):
        o=world(kind,box);th=o.field(TWO,g);chi=g.normal(size=o.n);e=[o.ends(o.rule(x),rho) for x in(th,th+chi[o.i]-chi[o.j])];f=o.ends(o.rule(th),rho,True);print(kind,'cells',o.n,'| only names changed: weight moves %.0e'%abs(e[0][1]-e[1][1]),'| short numbers instead of long: %.0e'%abs(f[1]-e[0][1]),'| a constant part turns about no wall: %.0e'%abs(o.F@o.D).max(),'| every round closes: %.0e'%abs(o.F@(chi[o.i]-chi[o.j])).max(),'| shorter way to the weight: %.0e'%abs(o.weight(o.rule(th),rho)-e[0][1]),'| other way for large nets:',np.round(lightest(o,o.sparse(th,rho),rho),3) if kind=='rows' else '','exact',np.round(e[0][0][:4],3))
if __name__=='__main__' and ARG15[1:]==['run']:
    from multiprocessing import Pool
    for a in JOBS:world(a[1],a[2])
    R=[]
    with Pool(4) as p:
        for x in p.imap_unordered(job,JOBS,chunksize=1):
            R.append(x);json.dump(R,open(f'{HERE}/coexist_runs.json','w'),indent=1)
            if len(R)%10==0:print(len(R),'of',len(JOBS),flush=True)
    print('all done')
if __name__=='__main__' and ARG15[1:]==['score']:
    R=json.load(open(f'{HERE}/coexist_runs.json'));M={};G={}
    def c1(kind,V,al,rho):return np.array([x['costs'][0] for x in R if x['what']=='matter' and x['kind']==kind and round(np.prod(x['box']))==V and x['strength']==al and x['depth']==rho and x['costs']])
    for nm,kind,al,rho,VS in(('two answers, rows','rows',TWO,4.,(16,81,256)),('two answers, chance','chance',TWO,6.,(8,32)),('three answers, rows','rows',THREE,4.,(16,81,256)),('no field, rows','rows',0.,4.,(16,81,256)),('two answers, rows, too shallow','rows',TWO,1.,(16,81))):
        c=[c1(kind,V,al,rho) for V in VS];m=[x.mean() for x in c];p=np.log(m[0]/m[-1])/np.log(VS[-1]/VS[0]);e=np.hypot(c[0].std()/len(c[0])**.5/m[0],c[-1].std()/len(c[-1])**.5/m[-1])/np.log(VS[-1]/VS[0]);M[nm]=dict(places=VS,lightest=[float(x) for x in m],power=float(p),error=float(e),verdict='light' if .12<=p<=.5 else 'made heavy by the force' if p>.75 else 'never light' if p<.08 else 'not decided')
    e2=4*np.pi*TWO
    for kind,rho,BS in(('rows',4.,[(2,2,2,T) for T in(2,4,6)]),('chance',6.,[(1.7,)*4,(1.7,1.7,1.7,3.4)])):
        O=[]
        for B in BS:
            q=[x for x in R if x['what']=='light' and x['kind']==kind and tuple(x['box'])==B and None not in x['logs']];L=np.array([x['logs'] for x in q]);u=q[0]['unit'];w=np.exp(L[:,0]-L[:,0].max());f=lambda i:-np.log((w[i]@np.exp(L[i,1:]-L[i,:1])).mean()/w[i].sum())/u;n=len(w);a=np.arange(n);J=[f(np.delete(a,i)) for i in a];s=((n-1)*np.var(J))**.5;O.append(dict(box=B,draws=n,wave=q[0]['wave'],answer=float(f(a)),error=float(s),gap=float(1-e2*f(a)),gap_error=float(e2*s),weights_that_count=float(w.sum()**2/(w@w)/n)))
        k=O[-1]['gap']/O[0]['gap'];G[kind]=dict(by_length=O,kept=k,verdict='nothing is said' if min(x['weights_that_count'] for x in O)<.2 else 'light stays light' if k>.8 and O[-1]['gap']>.5 else 'light is lost' if k<.5 else 'not decided')
    json.dump(dict(matter=M,light=G),open(f'{HERE}/coexist.json','w'),indent=1);print(open(f'{HERE}/coexist.json').read())
AGAIN=[('light','rows',(2,2,2,4),TWO,4.,1000+s) for s in range(72)]+[('matter','chance',(32**.25,)*4,TWO,6.,1000+s) for s in range(20)]+[('light','rows',(2,)*4,TWO,4.,1000+s) for s in range(128)]+[('matter','chance',(8**.25,)*4,TWO,6.,1000+s) for s in range(48)]
def calm(x):# the lightest cost that the same world has with no moving field: it comes from the constant part alone
    o=world(x['kind'],tuple(x['box']));g=np.random.default_rng(71000+x['draw']);g.normal(size=o.F.shape[0]);t=g.random(4);return float(np.linalg.norm(2*np.pi*np.minimum(t,1-t)/o.box))
if __name__=='__main__' and ARG15[1:]==['again']:
    from multiprocessing import Pool
    for a in AGAIN:world(a[1],a[2])
    R=[]
    with Pool(4) as p:
        for x in p.imap_unordered(job,AGAIN,chunksize=1):
            R.append(x);json.dump(R,open(f'{HERE}/coexist_again_runs.json','w'),indent=1)
            if len(R)%10==0:print(len(R),'of',len(AGAIN),flush=True)
    print('all done')
if __name__=='__main__' and ARG15[1:]==['last']:
    R=json.load(open(f'{HERE}/coexist_again_runs.json'));q={V:np.array([x['costs'][0]/calm(x) for x in R if x['what']=='matter' and round(np.prod(x['box']))==V and x['costs']]) for V in(8,32)};m={V:q[V].mean() for V in q};e={V:q[V].std()/len(q[V])**.5/m[V] for V in q};p=.25+np.log(m[8]/m[32])/np.log(4);pe=np.hypot(e[8],e[32])/np.log(4);O=dict(matter=dict(quotient={str(V):float(m[V]) for V in m},draws={str(V):len(q[V]) for V in q},power=float(p),error=float(pe),verdict='light' if .12<=p<=.5 else 'made heavy by the force' if p>.75 else 'never light' if p<.08 else 'not decided'));B=[];e2=4*np.pi*TWO
    for T in(2,4):
        r=[x for x in R if x['what']=='light' and x['box'][3]==T and None not in x['logs']];L=np.array([x['logs'] for x in r]);u=r[0]['unit'];w=np.exp(L[:,0]-L[:,0].max());a=np.arange(len(w));f=lambda i:-np.log((w[i]@np.exp(L[i,1:]-L[i,:1])).mean()/w[i].sum())/u;J=[f(np.delete(a,i)) for i in a];s=((len(a)-1)*np.var(J))**.5;B.append(dict(length=T,draws=len(a),answer=float(f(a)),error=float(s),gap=float(1-e2*f(a)),gap_error=float(e2*s),draws_that_count=float(w.sum()**2/(w@w))))
    k=B[1]['gap']/B[0]['gap'];O['light']=dict(by_length=B,kept=k,verdict='nothing is said' if min(x['draws_that_count'] for x in B)<12 or max(x['gap_error'] for x in B)>.12 else 'light stays light' if k>.8 and B[1]['gap']>.5 else 'light is lost' if k<.5 else 'not decided');json.dump(O,open(f'{HERE}/coexist_again.json','w'),indent=1);print(open(f'{HERE}/coexist_again.json').read())
if __name__=='__main__' and ARG15[1:]==['third']:
    from multiprocessing import Pool
    world('rows',(2,2,2,4));R=[]
    with Pool(4) as p:
        for x in p.imap_unordered(job,[('light','rows',(2,2,2,4),TWO,4.,2000+s) for s in range(80)],chunksize=1):R.append(x);json.dump(R,open(f'{HERE}/coexist_third_runs.json','w'),indent=1)
    print('all done')
if __name__=='__main__' and ARG15[1:]==['pooled']:
    R=sum((json.load(open(f'{HERE}/{f}.json')) for f in('coexist_runs','coexist_again_runs','coexist_third_runs')),[]);B=[];e2=4*np.pi*TWO
    for T in(2,4):
        r=[x for x in R if x['what']=='light' and x['kind']=='rows' and x['box'][3]==T and None not in x['logs']];L=np.array([x['logs'] for x in r]);u=r[0]['unit'];w=np.exp(L[:,0]-L[:,0].max());a=np.arange(len(w));f=lambda i:-np.log((w[i]@np.exp(L[i,1:]-L[i,:1])).mean()/w[i].sum())/u;J=[f(np.delete(a,i)) for i in a];s=((len(a)-1)*np.var(J))**.5;B.append(dict(length=T,draws=len(a),answer=float(f(a)),error=float(s),gap=float(1-e2*f(a)),gap_error=float(e2*s),draws_that_count=float(w.sum()**2/(w@w))))
    k=B[1]['gap']/B[0]['gap'];O=dict(by_length=B,kept=k,verdict='nothing is said' if min(x['draws_that_count'] for x in B)<12 or max(x['gap_error'] for x in B)>.12 else 'light stays light' if k>.8 and B[1]['gap']>.5 else 'light is lost' if k<.5 else 'not decided');json.dump(O,open(f'{HERE}/coexist_third.json','w'),indent=1);print(open(f'{HERE}/coexist_third.json').read())
