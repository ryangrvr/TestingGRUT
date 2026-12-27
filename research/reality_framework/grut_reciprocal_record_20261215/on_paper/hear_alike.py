"""Does a space grow from tones if no place is special? For HEAR_ALIKE.md.
python hear_alike.py run      the frozen test, about three minutes on four cores; writes hear_alike_runs.json
python hear_alike.py score    once; writes hear_alike.json"""
import sys,os,json,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['music.py','n'];import music as M
from multiprocessing import Pool
from scipy.spatial import ConvexHull
from scipy.sparse.csgraph import dijkstra
def solid(n,rng):return M.graph(max(8,int(round((n+15)/5.6))),int(rng.integers(1e6)))# cells of a three-dimensional space without order. Each touches four
def sheet(n,rng):# a flat closed sheet without order in which each piece touches four: the sides of random triangles, two sides being neighbours if they meet in a triangle next to each other
    P=rng.normal(size=(max(6,round(n/3)+2),3));P/=np.linalg.norm(P,axis=1)[:,None];E={};A=[]
    for t in ConvexHull(P).simplices:k=[E.setdefault(tuple(sorted((t[a],t[a-1]))),len(E)) for a in range(3)];A+=[(k[0],k[1]),(k[1],k[2]),(k[2],k[0])]
    B=np.zeros((len(E),)*2);np.add.at(B,tuple(np.array(A).T),1);return B+B.T
def sized(kind,n,rng):# one with n pieces, or within three in a hundred
    k=n
    while 1:
        A=kind(k,rng)
        if abs(len(A)-n)<=.03*n and A.max()==1:return A
        k=max(20,int(round(k+(n-len(A))*.7+rng.integers(-2,3))))
def tones(A):l=np.linalg.eigvalsh(np.diag(A.sum(1))-A);l[0]=0.;return l
def typical(W,n):q=np.linspace(0,1,n-1);return np.append(0.,np.mean([np.interp(q,np.linspace(0,1,len(A)-1),tones(A)[1:]) for A in W],0))# music that belongs to no space: the first, second, third tone and so on, each averaged over many spaces
TS=(.5,1,2,4,8,16.)
def value(lam,O,w):# contacts that are negative, and w times how differently places hear the music at each height of pitch
    n=len(lam);L=O.T@(lam[:,None]*O);P=np.maximum(L,0);np.fill_diagonal(P,0);e=(P**2).sum();G=2*(L@P-P@L)
    if w:
        for t in TS:d=np.exp(-t*lam);Q=O.T@(d[:,None]*O);m=d.sum()/n;q=np.diag(Q)/m-1;e+=w*(q**2).sum();W=2*w*q/m;G=G+(Q*W[None]-W[:,None]*Q)
    A=(G-G.T)/2;s=A.mean(1);return e,A-s[:,None]+s[None]# the silent tone stays even: places are equally large
def settle(lam,O,w,it):# steepest way down, with memory of the last step. Pitches never change
    n=len(lam);e,G=value(lam,O,w)
    for k in range(it):
        if k==0:D=-G
        else:D=-G+max(0,(G*(G-H)).sum()/(H*H).sum())*D;D=D if (D*G).sum()<0 else -G
        s=(D*G).sum()
        if s>-1e-26:break
        t=.1/np.linalg.norm(D) if k==0 else min(3*t,2/np.linalg.norm(D))
        while 1:
            Q=O@np.linalg.solve(np.eye(n)-t*D/2,np.eye(n)+t*D/2);e2,G2=value(lam,Q,w)
            if e2<=e+1e-4*t*s or t<1e-13:break
            t/=2
        if t<1e-13:break
        O,e,H,G=Q,e2,G,G2
    return O,e
def look(C,d=4):# along the strongest contacts, four for each place on average: how many places lie within three steps, and how many steps it is from place to place
    n=len(C);v=np.sort(C[np.triu_indices(n,1)])[::-1];B=C>=max(v[int(d*n/2)-1],1e-12);np.fill_diagonal(B,False);D=dijkstra(B.astype(float),unweighted=True);return [float((D<=3).sum(1).mean()-1),float(D[(D>0)&np.isfinite(D)].mean())]
def grow(j):
    kind,n,seed,how=j;t=time.time();rng=np.random.default_rng(seed);f=dict(solid=solid,sheet=sheet)[kind];W=[sized(f,n,rng) for _ in range(8)];R=[M.shuffled(A,rng) for A in W];real,rand=np.mean([look(A) for A in W],0),np.mean([look(A) for A in R],0);lam=typical(R if how=='music of networks' else W,n)
    O=np.linalg.qr(np.vstack([np.full(n,n**-.5),rng.normal(size=(n-1,n))]).T)[0].T;O=O*np.sign(O[0,0])
    if how=='no rule':O,e=settle(lam,O,0.,3000)
    else:
        for w,it in((10,300),(3,300),(1,400),(.3,500),(.1,700),(.03,900),(.01,900)):O,e=settle(lam,O,w,it)
    L=O.T@(lam[:,None]*O);C=np.maximum(-L,0);np.fill_diagonal(C,0);g=look(C);D=np.exp(-np.array(TS)[:,None]*lam);h=D@O**2;return dict(kind=kind,places=n,seed=seed,how=how,within_three=[float(real[0]),float(rand[0]),g[0]],steps=[float(real[1]),float(rand[1]),g[1]],score=[float((g[i]-rand[i])/(real[i]-rand[i])) for i in(0,1)],hear_differently=float((h/h.mean(1,keepdims=True)-1).std(1).max()),negative=float((np.maximum(L-np.diag(np.diag(L)),0)**2).sum()),count=float(np.median(C.sum(1)**2/(C**2).sum(1))),heard=float(lam.mean()**2/lam.var()),seconds=time.time()-t)
JOBS=[(k,n,7000+10*n+s,'alike') for k in('solid','sheet') for n in(70,90,110) for s in(1,2)]+[(k,90,7900+s,h) for k in('solid','sheet') for h in('no rule','music of networks') for s in(3,4)]
def score():
    A=json.load(open(f'{HERE}/hear_alike_runs.json'));q=lambda k,h:[float(np.mean(r['score'])) for r in A if r['kind']==k and r['how']==h];V={};T={}
    for k in('solid','sheet'):
        a,b,c=q(k,'alike'),q(k,'no rule'),q(k,'music of networks');T[k]=dict(with_the_rule=a,without_it=b,music_of_networks=c);V[k]='nothing is said: it comes without the rule or without the music' if max(b)>.4 or np.median(a)-np.median(c)<.2 else 'grows' if sum(.6<=x<=1.5 for x in a)>=5 and np.median(a)>=.75 else 'does not grow' if np.median(a)<.4 else 'not decided'
    s={k:[r for r in A if r['kind']==k and r['how']=='alike'] for k in('solid','sheet')};V['only the tones tell solid from sheet']='yes' if all(max(r['within_three'][2] for r in s['sheet'] if r['places']==n)<min(r['within_three'][2] for r in s['solid'] if r['places']==n) for n in(70,90,110)) else 'no';json.dump(dict(verdict=V,scores=T,within_three={k:[[r['places'],*[round(x,1) for x in r['within_three']]] for r in v] for k,v in s.items()},neighbours_that_count=[min(r['count'] for r in A if r['how']=='alike'),max(r['count'] for r in A if r['how']=='alike')]),open(f'{HERE}/hear_alike.json','w'),indent=1);print(open(f'{HERE}/hear_alike.json').read())
if __name__=='__main__' and ARG[1]=='run':
    with Pool(4) as p:A=p.map(grow,sorted(JOBS,key=lambda j:-j[1]),chunksize=1)
    json.dump(A,open(f'{HERE}/hear_alike_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='try':r=grow((ARG[2],int(ARG[3]),int(ARG[4]),ARG[5]));print({k:(np.round(v,3).tolist() if not isinstance(v,str) else v) for k,v in r.items()})
if __name__=='__main__' and ARG[1]=='score':score()
