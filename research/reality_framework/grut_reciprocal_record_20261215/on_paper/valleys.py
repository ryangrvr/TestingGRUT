"""Large walls. Five pieces settle from starts by chance, each by itself, until none can agree better with the others. No body is given to them. Then the entangled state is calculated in the few states around the place where they settled. For NO_BODY_GIVEN.md.
python valleys.py check      against the full calculation with the older comparison, and with more states
python valleys.py foretell   what is expected of the frozen test
python valleys.py run        the frozen test; writes no_body_runs.json
python valleys.py score      once; writes no_body.json"""
import sys,os,json,math,time,itertools as it
argv3=list(sys.argv);HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['x','n']
import numpy as np
from the_turn import Five,six
from no_body_given import Local
from scipy.sparse.linalg import LinearOperator,eigsh
class Old(Local):# the comparison of the last page: it has the body in it
    def bilinear(s):
        Five.bilinear(s);s.R=None;s.T=[]
        for (a,b),C in s.C.items():s.T.append((a,b,np.array([-15*sum(C[i,l]*s.O[a][i] for i in(0,1)) for l in(0,1)]),np.array(s.O[b])))
    act=Local.act
def settle(s,rng,rounds=4000,start=None):# each piece in turn takes its best state, given the others
    v=[rng.normal(size=n)+1j*rng.normal(size=n) for n in s.n] if start is None else start;v=[x/np.linalg.norm(x) for x in v];m={}
    ex=lambda x,A:np.einsum('i,kij,j->k',x.conj(),A,x).real
    for q,(a,b,A,B) in enumerate(s.T):m[q]=[ex(v[a],A),ex(v[b],B)]
    old=9.
    for r in range(rounds):
        F=[]
        for p in range(5):
            H=s.S[p]+0
            for q,(a,b,A,B) in enumerate(s.T):
                if a==p:H=H-np.tensordot(m[q][1],A,1)/15
                if b==p:H=H-np.tensordot(m[q][0],B,1)/15
            w,u=np.linalg.eigh(H);x=v[p]=u[:,0];F.append(u)
            for q,(a,b,A,B) in enumerate(s.T):
                if a==p:m[q][0]=ex(x,A)
                if b==p:m[q][1]=ex(x,B)
        e=sum(np.vdot(v[p],s.S[p]@v[p]).real for p in range(5))-sum(m[q][0]@m[q][1] for q in m)/15
        if old-e<1e-13:break
        old=e
    return e,v,F
def hand(s,a,x=None):# the handed volume of a piece, as an operator
    X=s.XX[a] if hasattr(s,'XX') and s.XX else {(0,2):s.X[a][0],(0,1):s.X[a][1]};return 1j*(X[0,1]@X[0,2]-X[0,2]@X[0,1])
def valley(s,F,d,signs=(1,)*5):# d states of one handedness in each piece, around the place where it settled
    B=[]
    for a in range(5):
        U=F[a][:,:min(2*d,s.n[a])];w,u=np.linalg.eigh(U.conj().T@hand(s,a)@U);o=np.argsort(-signs[a]*w)[:len(w)//2];B.append(U@u[:,o])
    return B
class Small:# the same comparison in the few states that are kept
    def __init__(q,s,B):q.n=[b.shape[1] for b in B];f=lambda a,M:B[a].conj().T@M@B[a];q.S=[f(a,s.S[a]) for a in range(5)];q.T=[(a,b,np.array([f(a,m) for m in A]),np.array([f(b,m) for m in C])) for a,b,A,C in s.T]
    act=Local.act
    def lowest(q,k=1):
        N=int(np.prod(q.n));w,v=eigsh(LinearOperator((N,N),matvec=lambda y:q.act(y).ravel(),dtype=complex),k=k,which='SA',tol=1e-7,v0=np.random.default_rng(3).normal(size=N)+0j);i=np.argsort(w);return w[i],v[:,i]
def rings(s):# the six-numbers of the gluing rule, once for all
    e=lambda p:s.I[(p%10)//2] if p%2==0 else np.array([s.link((p%10)//2,(p%10)//2+1)]);par={int(e(p)[0]+e(p+5)[0])%2 for p in range(6)};assert len(par)==1;xs=np.arange(par.pop(),3*max(s.J,s.K)+1,2);T=[]# corrected on 29 December after the reviewer: the parity comes from the ring, not from the smallest wall
    for p in range(5):
        q=p+1;r=s.link(q//2,q//2+(2 if q%2==0 else -2));A,B,C,D=e(p),e(p+5),e(p+6),e(p+1);T.append(np.array([[[[[six(int(a),int(b),int(x),int(c),int(d),r) for d in D] for c in C] for b in B] for a in A] for x in xs]).reshape(len(xs),len(A)*len(B),len(C)*len(D)))
    return xs,T
def seen(s,B,rg):# the glued state in the kept states. Pieces stand in the ring 0,3,1,4,2
    xs,T=rg;W=[(b.conj()*np.sqrt(s.I[a]+1.)[:,None]) for a,b in enumerate(B)];y=0
    for k,x in enumerate(xs):
        if abs(T[0][k]).max()==0:continue
        M=np.einsum('ad,aA->Aad',T[0][k],W[0]);M=np.einsum('Aad,db,dD->ADab',M,T[1][k],W[3],optimize=True);M=np.einsum('ADab,be,bB->ADBae',M,T[2][k],W[1],optimize=True);M=np.einsum('ADBae,ec,eE->ADBEac',M,T[3][k],W[4],optimize=True);y=y+(x+1.)*np.einsum('ADBEac,ca,cC->ABCDE',M,T[4][k],W[2],optimize=True)
    return y
def part(J,K,d=8,kind=Local,rg=None,F=None,seed=1,info=False):
    s=kind(J,K);e,v,F=settle(s,np.random.default_rng(seed)) if F is None else (0,0,F);B=valley(s,F,d);q=Small(s,B);w,u=q.lowest(1);y=seen(s,B,rg or rings(s));N=(4*K+6*J)/20+.5;z=np.vdot(u[:,0],y.ravel());return dict(J=J,K=K,settled=float(e),least=float(w[0]),part=float(abs(z)*N**2.25*2**.5),phase=float(np.angle(z)),S=s.size_turn(),states=q.n,hand=[float(np.linalg.eigvalsh(b.conj().T@hand(s,a)@b).min()/np.linalg.eigvalsh(hand(s,a)).max()) for a,b in enumerate(B)])
if __name__=='__main__' and argv3[1:]==['check']:
    old={(c['J'],c['K']):c['seen'] for c in json.load(open(f'{HERE}/the_turn.json'))['cases']}
    for J,K in((13,13),(16,16),(12,10),(14,16)):
        for d in(4,6,8):
            t0=time.time();r=part(J,K,d,Old);print('older comparison',J,K,'kept',d,'least x j %.4f'%(r['least']*J/2),'part %.4f'%r['part'],'full calculation %.4f'%old[J,K],'handed',np.round(r['hand'],2),round(time.time()-t0,1),flush=True)
P10=list(it.combinations(range(5),2))
def sizes2(q):# squares of the sizes of the ten walls (a wall ab leaves out the corners a and b) and the turns there, from the ten squared edges
    D=np.zeros((5,5))
    for (a,b),x in zip(P10,q):D[a,b]=D[b,a]=x
    A=[];
    for a,b in P10:c,d,e=[k for k in range(5) if k not in(a,b)];p,r,u=D[c,d],D[c,e],D[d,e];A.append((4*p*r-(p+r-u)**2)/16)
    G=(D[0,1:,None]+D[0,None,1:]-D[1:,1:])/2;w=np.linalg.eigvalsh(G);T=None
    if w[0]>0:P=np.vstack([np.zeros(4),np.linalg.cholesky(G)]);g=np.linalg.inv(np.column_stack([P,np.ones(5)]))[:4].T;g/=np.linalg.norm(g,axis=1)[:,None];T=np.arccos(np.clip(g@g.T,-1,1))
    return np.array(A),T
def true_body(A2):# the body with these ten sizes, near the even one. Used only to compare, never by the rule
    m=np.mean(A2);q=np.full(10,4*math.sqrt(m/3))
    for h in np.linspace(.1,1,10):
        w=m+h*(np.array(A2)-m)
        for _ in range(30):
            f=sizes2(q)[0]-w;J=np.array([(sizes2(q+1e-6*q[0]*e)[0]-sizes2(q-1e-6*q[0]*e)[0])/(2e-6*q[0]) for e in np.eye(10)]).T;s=np.linalg.solve(J,f);q=q-s
            if abs(s).max()<1e-11*q[0]:break
    return q,sizes2(q)[1]
class Ten(Local):# ten walls, all sizes free. The rule sees the sizes and nothing else
    def __init__(s,j):
        s.j=j;s.J=s.K=max(j.values());s.par=min(j.values())%2;s.link=lambda a,b:j[min(a%5,b%5),max(a%5,b%5)];w=s.w=[[s.link(a,a+k) for k in(1,2,3,4)] for a in range(5)];s.I=[np.arange(max(abs(p-r),abs(q-t)),min(p+r,q+t)+1,2) for p,q,r,t in w];s.n=[len(i) for i in s.I];s.X=[]
        for a in range(5):
            j_=s.w[a];c=[x/2*(x/2+1) for x in j_];I=s.I[a];D=np.diag((I/2*(I/2+1)-c[0]-c[2])/2);k=np.arange(max(abs(j_[0]-j_[1]),abs(j_[2]-j_[3])),min(j_[0]+j_[1],j_[2]+j_[3])+1,2);U=np.array([[math.sqrt((x+1.)*(y+1))*six(j_[0],j_[1],int(x),j_[3],j_[2],int(y)) for y in I] for x in k]);s.X.append((D,U.T@np.diag((k/2*(k/2+1)-c[0]-c[1])/2)@U))
        s.bilinear();s.edges2,s.turn=true_body([j[p]/2*(j[p]/2+1) for p in P10])
def body_found(s,v):# the ten squared edges that the settled pieces tell: share of the edge in each of its three walls, on both sides, brought to size by the wall. And how well the six answers for one edge agree
    E={p:[] for p in P10}
    for a,b in P10:
        t=[c for c in range(5) if c not in(a,b)];r=[]
        for u,x in((a,b),(b,a)):r.append([np.vdot(v[u],s.R[u][(x-u)%5-1,(c-u)%5-1]@v[u]).real for c in t])
        r=np.array(r);A=s.link(a,b)/2;A=A*(A+1)
        for z in r:
            g=2*(z[0]*z[1]+z[1]*z[2]+z[0]*z[2])-(z*z).sum()# 16 size^2 of a triangle whose three squared edges are z
            for c,x in zip(t,z):p=tuple(k for k in t if k!=c);E[p].append(x*math.sqrt(16*A/g))
    q=np.array([np.mean(E[p]) for p in P10]);return q,max(np.std(E[p])/np.mean(E[p]) for p in P10)
def ten(j,d=7,seed=1):
    t0=time.time();s=Ten(j);rng=np.random.default_rng(seed);e,v,F=settle(s,rng);q,un=body_found(s,v);B=valley(s,F,d);sm=Small(s,B);w,u=sm.lowest(1);y=seen(s,B,rings(s));N=sum(j.values())/20+.5;z=np.vdot(u[:,0],y.ravel());A,T=sizes2(q);return dict(j=[j[p] for p in P10],N=N,settled=float(e),least=float(w[0]),part=float(abs(z)*N**2.25*2**.5),S=s.size_turn(),round=roundness(s.edges2),edges_true=s.edges2.tolist(),edges_found=q.tolist(),uneven=float(un),turn_true=[float(s.turn[p]) for p in P10],turn_found=[float(T[p]) for p in P10] if T is not None else None,seconds=time.time()-t0)
def roundness(q):# volume^2 of the body against the even one with the same mean size
    D=np.zeros((5,5))
    for (a,b),x in zip(P10,q):D[a,b]=D[b,a]=x
    m=np.mean(np.sqrt(np.maximum(sizes2(q)[0],0)))*4/3**.5;return float(np.linalg.det((D[0,1:,None]+D[0,None,1:]-D[1:,1:])/2)/(5/16*m**4))
def by_chance(seed,mid,spread):g=np.random.default_rng(seed);return {p:int(mid+2*g.integers(-spread,spread+1)) for p in P10}
def body_of(j):# is there a body with these sizes?
    try:q,T=true_body([j[p]/2*(j[p]/2+1) for p in P10])
    except np.linalg.LinAlgError:return None
    return None if T is None or abs(sizes2(q)[0]-[j[p]/2*(j[p]/2+1) for p in P10]).max()>1e-6 or min(q)<=0 else roundness(q)
HEIGHT,BEGIN=.37965732627283656,2.3911010752322315# from the last page
def held():# sixteen cells by chance that have a body and are not flatter than half
    out=[]
    for mid,k,first in((28,1,301),(34,2,331)):
        n=0;s=first
        while n<8:
            j=by_chance(s,mid,k);r=body_of(j);s+=1
            if r and r>.5:out.append(j);n+=1
    return out
def fit(S,y):
    best=(9.,0,0)
    for f in np.linspace(0,math.pi,361):c=abs(np.cos(S-f));A=(c@y)/(c@c);best=min(best,(math.sqrt(np.mean((A*c-y)**2))/A if A>0 else 9.,A,f))
    return best
if __name__=='__main__' and argv3[1:]==['foretell']:
    o=[]
    for j in held():s=Ten(j);o.append(dict(j=[j[p] for p in P10],round=roundness(s.edges2),foretold=HEIGHT*abs(math.cos(s.size_turn()-BEGIN)),edges2=s.edges2.tolist()))
    json.dump(o,open(f'{HERE}/no_body_foretold.json','w'),indent=1);[print('|',' '.join(map(str,x['j'])),'| %.2f | %.3f |'%(x['round'],x['foretold'])) for x in o]
if __name__=='__main__' and argv3[1:]==['run']:
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(ten,held(),chunksize=1)
    json.dump(A,open(f'{HERE}/no_body_runs.json','w'),indent=1);print('done',len(A),'longest',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and argv3[1:]==['score']:
    R=json.load(open(f'{HERE}/no_body_runs.json'));W=json.load(open(f'{HERE}/no_body_foretold.json'));assert [r['j'] for r in R]==[w['j'] for w in W];off=np.concatenate([abs(np.array(r['edges_found'])/np.array(w['edges2'])-1) for r,w in zip(R,W)]);even=np.concatenate([abs(np.mean(w['edges2'])/np.array(w['edges2'])-1) for w in W]);mid,most,ev=float(np.median(off)),float(np.quantile(off,.95)),float(np.median(even))
    G='yes' if mid<=.02 and most<=.10 and ev>=3*mid else 'no' if mid>=.5*ev else 'not decided';S=np.array([r['S'] for r in R]);y=np.array([r['part'] for r in R]);w=np.array([x['foretold'] for x in W]);d=(y-w)/HEIGHT;rms=float(np.sqrt(np.mean(d**2)));L=np.linspace(.5,1.5,2001);q=np.array([fit(l*S,y)[0] for l in L]);l=float(L[q.argmin()]);still=float(np.std(y)/np.mean(y))
    T='nothing is said' if still<.25 else 'yes' if rms<=.10 and abs(d).max()<=.25 and abs(l-1)<=.015 else 'no' if rms>=.30 else 'not decided'
    json.dump(dict(finds_the_body=G,edges_off_middle=mid,edges_off_19_of_20=most,even_body_off=ev,turns_as_foretold=T,off=rms,off_most=float(abs(d).max()),best_factor=l,off_if_nothing_turns=still,cases=[dict(j=r['j'],round=x['round'],foretold=x['foretold'],seen=r['part'],edges_off=float(np.median(abs(np.array(r['edges_found'])/np.array(x['edges2'])-1)))) for r,x in zip(R,W)]),open(f'{HERE}/no_body.json','w'),indent=1);D=json.load(open(f'{HERE}/no_body.json'));print({k:v for k,v in D.items() if k!='cases'});[print(c['j'],'round %.2f foretold %.3f seen %.3f edges off %.3f'%(c['round'],c['foretold'],c['seen'],c['edges_off'])) for c in D['cases']]
