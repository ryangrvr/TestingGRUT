"""Does a world grown from tones stay a space as it gets larger? For WORLD_FROM_TONES.md. The rules are those of HEAR_ALIKE.md; the way down is faster, and the ruler counts all contacts.
python grow_up.py run      the frozen test, up to an hour on four cores; writes grow_up_runs.json as it goes
python grow_up.py score    once; writes grow_up.json"""
import sys,os,json,time
from collections import deque
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['h','n'];import hear_alike as H;np=H.np
from scipy.sparse.csgraph import dijkstra
TS=(.5,1,2,4,8,16.)
def value(lam,O,w):# contacts that are negative, and w times how differently places hear the music at each height of pitch
    n=len(lam);L=O.T@(lam[:,None]*O);P=np.maximum(L,0);np.fill_diagonal(P,0);e=float((P**2).sum(dtype=np.float64));A=L@P;A=2*(A-A.T)
    for t in TS:d=np.exp(-t*lam);k=int((d>1e-9*d.max()).sum());B=O[:k]*np.sqrt(d[:k,None]);Q=B.T@B;m=d.sum()/n;q=np.diag(Q)/m-1;e+=w*float((q**2).sum(dtype=np.float64));W=2*w*q/m;A=A+(Q*W[None]-W[:,None]*Q)
    s=A.mean(1);return e,A-s[:,None]+s[None]# the silent tone stays even: places are equally large
def turn(O,K):
    R=O+O@K;T=O@K
    for i in range(2,7):T=T@K/i;R=R+T
    return 1.5*R-.5*(R@R.T)@R
def settle(lam,O,w,it,enough=0.):# down the slope, with a memory of the last twelve steps. Pitches never change
    e,G=value(lam,O,w);M=deque(maxlen=12)
    for k in range(it):
        q=G.copy();a=[]
        for s,y,r in reversed(M):b=r*float((s*q).sum());a.append(b);q-=b*y
        q*=(1/M[-1][2]/float((M[-1][1]**2).sum())) if M else .1/float(np.linalg.norm(G))
        for (s,y,r),b in zip(M,reversed(a)):q+=s*(b-r*float((y*q).sum()))
        D=-q;sl=float((D*G).sum())
        if sl>=0:D=-G;sl=-float((G**2).sum());M.clear()
        t=min(1.,1.5/float(np.linalg.norm(D)))
        while 1:
            Q=turn(O,t*D);e2,G2=value(lam,Q,w)
            if e2<=e+1e-4*t*sl or t<1e-7:break
            t*=.4
        if t<1e-7:break
        y=G2-G;s=t*D;sy=float((s*y).sum())
        if sy>1e-7*float(np.linalg.norm(s)*np.linalg.norm(y)):M.append((s,y,1/sy))
        done=e-e2;O,e,G=Q,e2,G2
        if done<1e-7*e or e<enough:break
    return O,e
def split(O,rng):# every place becomes two. What was heard is still heard, equally in both. The new, higher tones are at random
    n=len(O);U=np.zeros((2*n,2*n),O.dtype);U[:n,0::2]=O/2**.5;U[:n,1::2]=O/2**.5;Q=np.linalg.qr(rng.normal(size=(n,n)))[0];U[n:,0::2]=Q/2**.5;U[n:,1::2]=-Q/2**.5;return U
def contacts(lam,O):L=(O.T.astype(float)@(lam[:,None]*O));C=np.maximum(-L,0);np.fill_diagonal(C,0);np.fill_diagonal(L,0);return C,float((np.maximum(L,0)**2).sum())
def way(C):# how far places are from each other. Every contact counts, and is as long as one over the root of its strength
    with np.errstate(divide='ignore'):D=dijkstra(np.where(C>1e-4*C.max(),1/np.sqrt(np.maximum(C,1e-12)),0))
    return float(D[D>0].mean())
def bench(kind,n,rng,many):f=dict(solid=H.solid,sheet=H.sheet)[kind];W=[H.sized(f,n,rng) for _ in range(many)];return H.typical(W,n),float(np.mean([way(A) for A in W])),float(np.mean([way(H.M.shuffled(A,rng)) for A in W]))
def world(kind,seed,top,say=lambda r:None):
    rng=np.random.default_rng(seed);t=time.time();n=60;lam,real,net=bench(kind,n,rng,8);O=np.linalg.qr(np.vstack([np.full(n,n**-.5),rng.normal(size=(n-1,n))]).T)[0].T;O=O*np.sign(O[0,0]);out=[]
    for w,it in((10,300),(3,300),(1,400),(.3,400),(.1,500),(.03,500)):O,e=settle(lam,O,w,it)
    while 1:
        C,neg=contacts(lam,O);D=np.exp(-np.array(TS)[:,None]*lam);h=D@O.astype(float)**2;out.append(dict(kind=kind,seed=seed,places=n,way=way(C),real=real,network=net,negative=neg,hear_differently=float((h/h.mean(1,keepdims=True)-1).std(1).max()),count=float(np.median(C.sum(1)**2/(C**2).sum(1))),seconds=time.time()-t));say(out[-1])
        if n>=top:return out
        O=split(O,rng);n*=2;lam,real,net=bench(kind,n,rng,3 if n<900 else 2);dt=np.float32 if n>=480 else float;O=O.astype(dt);l=lam.astype(dt)
        for w,it in(((1,200),(.3,300),(.1,400),(.03,500)) if n<480 else ((1,500),(.3,500),(.1,900),(.03,4000))):O,e=settle(l,O,w,it,6e-6*n if w==.03 else 0.)# larger worlds need more patience
JOBS=[('solid',s,960) for s in(9101,9102)]+[('sheet',s,480) for s in(9201,9202)]
def score():
    A=json.load(open(f'{HERE}/grow_up_runs.json'));V={};T={}
    for k,d,top in(('solid',3,960),('sheet',2,480)):
        R={s:{r['places']:r for r in A if r['kind']==k and r['seed']==s} for s in sorted({r['seed'] for r in A if r['kind']==k})};last=[R[s][top] for s in R];q=[(r['way']-r['network'])/(r['real']-r['network']) for r in last];ratio=[r['way']/r['real'] for r in last];g=lambda s,a:float(np.log(4)/np.log(R[s][top][a]/R[s][top//4][a]));dim=[g(s,'way') for s in R]
        V[k]='stays a space' if all(.75<=x<=1.4 for x in ratio) and all(x>.5 for x in q) and all(abs(x-d)<=.7 for x in dim) else 'becomes a network' if all(x<.5 for x in q) else 'not decided';T[k]=dict(over_real=ratio,between_network_and_real=q,dimension_from_two_doublings=dim,the_same_for_real_ones=[g(s,'real') for s in R],for_networks=[g(s,'network') for s in R],along_the_way={s:[[n,round(r['way']/r['real'],3)] for n,r in sorted(v.items())] for s,v in R.items()})
    json.dump(dict(verdict=V,table=T),open(f'{HERE}/grow_up.json','w'),indent=1);print(open(f'{HERE}/grow_up.json').read())
if __name__=='__main__' and ARG[1]=='run':
    A=[]
    def say(r):A.append(r);json.dump(A,open(f'{HERE}/grow_up_runs.json','w'),indent=1);print({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()},flush=True)
    for j in JOBS:world(*j,say)
    print('done',flush=True)
if __name__=='__main__' and ARG[1]=='try':world(ARG[2],int(ARG[3]),int(ARG[4]),lambda r:print({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()},'over real',round(r['way']/r['real'],3),flush=True))
if __name__=='__main__' and ARG[1]=='score':score()
