"""Can tones make a space? For MUSIC.md.
python music.py run      the frozen test, about a minute; writes music_runs.json
python music.py score    once; writes music.json
"""
import sys,os,json,itertools
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from scipy.sparse.csgraph import dijkstra,connected_components
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['light.py','.','none'];import light as l
SIX=((0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0))
def graph(m,seed):# one of our small spaces: which cells touch
    n,w,_=l.space(l.sphere(m,seed));A=np.zeros((n,n))
    for a,b in w:A[a,b]+=1;A[b,a]+=1
    return A
def places(C,rng):# if tones combine without discord there is one set of places on which each tone is simply loud or soft
    w,u=np.linalg.eigh(np.einsum('a,abc->bc',rng.normal(size=len(C)),C));return u,max(float(abs(u.T@c@u-np.diag(np.diag(u.T@c@u))).max()) for c in C)
def harmony(j):# tones that combine at random. Only the discord dies away: how much it matters in which order three tones are combined. The first tone is silent and changes nothing
    N,seed=j;rng=np.random.default_rng(seed);ix=tuple(np.array([(a,b,c) for a in range(1,N) for b in range(a,N) for c in range(b,N)]).T);e=N**-.5;a,b,c=np.indices((N,)*3);times=np.where((a==b)&(b==c),1,np.where((a==b)|(b==c)|(a==c),3,6))
    def full(x):
        C=np.zeros((N,)*3)
        for p in SIX:C[tuple(np.array(ix)[list(p)])]=x
        i=np.arange(N);C[0,i,i]=C[i,0,i]=C[i,i,0]=e;return C
    def f(x):C=full(x);M=C.reshape(N*N,N);T=(M@M.T).reshape((N,)*4);A=T-T.transpose(0,2,1,3);g=8*np.einsum('abcd,ecd->abe',A,C,optimize=True);return float((A**2).sum()),(sum(g.transpose(p) for p in SIX)/6*times)[ix]
    x=rng.normal(size=len(ix[0]))*e;f0=f(x)[0];q=minimize(f,x,jac=True,method='L-BFGS-B',options=dict(maxiter=20000,maxfun=40000,ftol=1e-18,gtol=1e-11));u,off=places(full(q.x),rng);return dict(kind='harmony',tones=N,seed=seed,discord=[f0,float(q.fun)],places=int((u[0]**2>1e-9).sum()),off=off)
def steps(C,want=4.):# how many steps from place to place, along the strongest contacts, as many as give each place four on average
    n=len(C);i=np.triu_indices(n,1);v=np.sort(C[i])[::-1];B=C>=v[int(want*n/2)-1];np.fill_diagonal(B,False);k,lab=connected_components(B);big=lab==np.bincount(lab).argmax();d=dijkstra(B[np.ix_(big,big)].astype(float),unweighted=True);return float(d[d>0].mean()),float(big.mean())
def shuffled(A,rng):# the same number of neighbours, partners at random
    e=np.array([(a,b) for a in range(len(A)) for b in range(a) for _ in range(int(A[a,b]))])
    for _ in range(200*len(e)):
        i,k=rng.integers(len(e),size=2);a,b,c,d=*e[i],*e[k]
        if len({a,b,c,d})==4 and not any({x,y}=={int(p),int(q)} for x,y in((a,d),(c,b)) for p,q in e[(e==x).any(1)]):e[i],e[k]=(a,d),(c,b)
    B=np.zeros_like(A);np.add.at(B,(e[:,0],e[:,1]),1);return B+B.T
def pitches(j):# keep the pitches of a space, forget all else, start from places at random. The only demand: no contact is negative
    m,seed=j;rng=np.random.default_rng(seed);A=graph(m,seed);n=len(A);L0=np.diag(A.sum(1))-A;lam,V=np.linalg.eigh(L0);lam[0]=0.;O=np.linalg.qr(np.vstack([np.full(n,n**-.5),rng.normal(size=(n-1,n))]).T)[0].T;O*=np.sign(O[0,0])
    def look(O):L=O.T@(lam[:,None]*O);P=np.maximum(L,0);np.fill_diagonal(P,0);return L,P,float((P**2).sum())
    L,P,e=look(O);e0=e
    for k in range(3000):
        G=2*(L@P-P@L)
        if k==0:D=-G
        else:D=-G+max(0,(G*(G-H)).sum()/(H*H).sum())*D;D=D if (D*G).sum()<0 else -G
        H=G;s=(D*G).sum();t=1/np.linalg.norm(D) if k==0 else min(4*t,1/np.linalg.norm(D))
        while 1:
            Q=O@np.linalg.solve(np.eye(n)-t*D/2,np.eye(n)+t*D/2);r=look(Q)
            if r[2]<=e+1e-4*t*s or t<1e-14:break
            t/=2
        O=Q;L,P,e=r
        if e<1e-20*e0 or t<1e-14:break
    C=np.maximum(-L,0);np.fill_diagonal(C,0);U=V.T;h=np.einsum('ax,bx,cx->abc',U,U,U,optimize=True);u,off=places(h,rng);F=np.array([np.diag(u.T@c@u) for c in h]);W=np.abs(np.round(-(F.T@(lam[:,None]*F))*(1-np.eye(n))/1,9));W=W*(4/W.sum(1).mean());own,rd,got,back=steps(A),steps(shuffled(A,rng)),steps(C),steps(W)
    return dict(kind='pitches',cells=n,seed=seed,negative=[e0,e],neighbours_heard=float(lam.mean()**2/lam.var()),neighbours_that_count=float(np.median(C.sum(1)**2/(C**2).sum(1))),steps=dict(space=own,at_random=rd,from_pitches=got,from_full_harmony=back),how_much_of_a_space=dict(from_pitches=(got[0]-rd[0])/(own[0]-rd[0]),from_full_harmony=(back[0]-rd[0])/(own[0]-rd[0])))
JOBS=[(harmony,(N,1000*N+s)) for N in(8,16,24,32) for s in range(10)]+[(pitches,(m,s)) for m,s in((20,51),(20,52),(25,53),(25,54),(30,55),(30,56))]
def do(j):return j[0](j[1])
def score():
    A=json.load(open(f'{HERE}/music_runs.json'));H=[r for r in A if r['kind']=='harmony'];P=[r for r in A if r['kind']=='pitches'];good=sum(r['discord'][1]<1e-12*r['discord'][0] and r['places']==r['tones'] and r['off']<1e-5 for r in H);f=[r['how_much_of_a_space']['from_pitches'] for r in P];b=[r['how_much_of_a_space']['from_full_harmony'] for r in P];cnt=[r['neighbours_that_count'] for r in P];neg=max(r['negative'][1]/r['negative'][0] for r in P)
    V={'harmony makes places':'yes' if good>=38 else 'no' if good<=20 else 'not decided','pitches make neighbours':'yes' if neg<1e-6 and all(3<=c<=10 for c in cnt) else 'no' if min(cnt)>20 else 'not decided','pitches make a space':'nothing is said' if min(b)<.95 else 'yes' if min(f)>.8 else 'no' if max(f)<.3 else 'not decided','the full harmony of a space gives it back':'yes' if min(b)>.95 else 'no'}
    json.dump(dict(verdict=V,places=f'{good} of {len(H)}',negative_left=neg,neighbours_that_count=[min(cnt),max(cnt)],neighbours_heard=[min(r['neighbours_heard'] for r in P),max(r['neighbours_heard'] for r in P)],how_much_of_a_space=dict(from_pitches=[min(f),max(f)],from_full_harmony=[min(b),max(b)])),open(f'{HERE}/music.json','w'),indent=1);print(open(f'{HERE}/music.json').read())
if __name__=='__main__' and ARG[1]=='run':
    with Pool(4) as p:A=p.map(do,JOBS[::-1],chunksize=1)
    json.dump(A,open(f'{HERE}/music_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':score()
if __name__=='__main__' and ARG[1]=='try':
    for j in((8,1),(32,2)):print(harmony(j))
    print(json.dumps(pitches((20,3))))
if __name__=='__main__' and ARG[1]=='eight':# five cells, one of them cut into four: every way to give and receive
    s=[c for c in itertools.combinations(range(5),4)];c=s[0];n,w,_=l.space([list(q) for q in s[1:]+[tuple(sorted([v for v in c if v!=u]+[5])) for u in c]]);k=[x for x in itertools.product((1,-1),repeat=len(w)) if all(sum(x[i] if w[i][0]==v else -x[i] if w[i][1]==v else 0 for i in range(len(w)))==0 for v in range(n))];print('cells',n,'contacts',len(w),'ways',len(k),'each contact one way in',sorted({float((np.array(k)[:,i]>0).mean()) for i in range(len(w))}),'of them')
