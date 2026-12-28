"""One exact world with both rules: no two places alike, and halves handed over with no number preferred. Is the second place that is set in motion near the first? For BOTH_IN_ONE.md.
All shells up to m are filled, and there are q halves a side more than the least. The law: motion k(k+2)/2, and lam/N times the sum over pairs of all kinds of turns up to 'kinds', each as often as it has ways to be told, as far as it keeps the number of halves.
python both_in_one.py check    against the page before and the reviewer's obstruction
python both_in_one.py run      the frozen test; writes both_in_one_runs.json
python both_in_one.py score    once; writes both_in_one.json"""
import sys,os,json,math,itertools as it,time
from functools import lru_cache
from collections import defaultdict
import numpy as np
from scipy.sparse import csr_matrix,diags
from scipy.sparse.linalg import expm_multiply
HERE=os.path.dirname(os.path.abspath(__file__));ARG=list(sys.argv);SHELL=lambda m:sum((k+1)**2 for k in range(m+1));F=math.factorial
@lru_cache(None)
def cg(a,x,b,y,c,z):# sizes and positions doubled
    if x+y!=z or c<abs(a-b) or c>a+b or (a+b+c)%2 or abs(x)>a or abs(y)>b or abs(z)>c:return 0.
    f=lambda n:F(n//2);s=0
    for k in range(0,(a+b-c)//2+1):
        d=[(a+b-c)//2-k,(a-x)//2-k,(b+y)//2-k,(c-b+x)//2+k,(c-a-y)//2+k]
        if min(d)>=0:s+=(-1)**k/(F(k)*math.prod(F(i) for i in d))
    return math.sqrt((c+1)*f(a+b-c)*f(a-b+c)*f(-a+b+c)/F((a+b+c)//2+1))*math.sqrt(f(a+x)*f(a-x)*f(b+y)*f(b-y)*f(c+z)*f(c-z))*s
class Orb:
    def __init__(o,top):o.L=[(k,x,y) for k in range(top+1) for x in range(-k,k+1,2) for y in range(-k,k+1,2)];o.ix={a:i for i,a in enumerate(o.L)};o.k=np.array([a[0] for a in o.L])
def num(kp,k,q,gx,gy,x,y):# <kp, x+gx, y+gy| the kind q with (gx,gy) |k,x,y>, for waves of length one
    return math.sqrt((k+1)*(q+1)/(kp+1))*cg(k,x,q,gx,kp,x+gx)*cg(k,y,q,gy,kp,y+gy)
def states(o,m,q,M):# holes and raised places with q units more than the least, and the given positions of the whole
    sea=[i for i,a in enumerate(o.L) if a[0]<=m];base=sum(1<<i for i in sea);out=[]
    H,P=defaultdict(list),defaultdict(list)
    cost=lambda c,sg:sum(sg*(o.L[i][0]-m) for i in c)
    for n in range(0,q+1):
        hs=[i for i in sea if m-o.L[i][0]<=q-n] if n else [];ps=[i for i,a in enumerate(o.L) if m<a[0]<=m+q-n+1] if n else []
        hc,pc=defaultdict(list),defaultdict(list)
        for c in it.combinations(hs,n):
            e=cost(c,-1)
            if e<=q-n:hc[e,sum(o.L[i][1] for i in c),sum(o.L[i][2] for i in c)].append(sum(1<<i for i in c))
        for c in it.combinations(ps,n):
            e=cost(c,1)
            if n<=e<=q:pc[e,sum(o.L[i][1] for i in c),sum(o.L[i][2] for i in c)].append(sum(1<<i for i in c))
        for (e,x,y),h in hc.items():
            for p in pc.get((q-e,M[0]+x,M[1]+y),[]):out+=[(base&~a|p,n) for a in h]
    return [a for a,_ in out],np.array([n for _,n in out]),base
bits=lambda s:[i for i in range(s.bit_length()) if s>>i&1]
def between(s,a,b):lo,hi=(a,b) if a<b else (b,a);return -1 if ((s>>(lo+1))&((1<<(hi-lo-1))-1)).bit_count()&1 else 1
class World:
    def __init__(w,m,q,kinds,lam,start=None):# start: the push gives one place q units at one spot. All directions are alike, so the one with the largest position is enough
        w.m,w.q,w.N=m,q,SHELL(m);w.o=o=Orb(m+q);w.M=(q,q);w.S,w.pairs,w.base=states(o,m,q,w.M);w.ix={s:i for i,s in enumerate(w.S)};n=len(w.S);w.n=n
        w.E=np.array([sum(o.L[i][0]*(o.L[i][0]+2) for i in bits(s&~w.base))-sum(o.L[i][0]*(o.L[i][0]+2) for i in bits(w.base&~s)) for s in w.S])/2.;H=diags(w.E).tocsr().astype(float);w.cache={(q,w.M):(w.S,w.ix)};own=np.zeros(len(o.L))
        for kind in kinds:
            for d in range(kind%2,kind+1,2):# d halves a side go over
                f=lam/w.N*(1. if d else .5)
                for gx in range(-kind,kind+1,2):
                    for gy in range(-kind,kind+1,2):
                        for i,(k,x,y) in enumerate(o.L):
                            if k-d>=0:
                                v=num(k,k-d,kind,gx,gy,x-gx,y-gy) if abs(x-gx)<=k-d and abs(y-gy)<=k-d else 0.;own[i]+=f*v*v
                        if d<=q:B=w.down(kind,d,gx,gy);H=H+f*(B.T@B)
        w.H=(H-diags(np.array([sum(own[i] for i in bits(s&~w.base))-sum(own[i] for i in bits(w.base&~s)) for s in w.S]))).tocsr()
    def down(w,kind,d,gx,gy):# the adjoint of the kind (gx,gy) that adds d: takes d off one place, summed over places
        o=w.o;q2=w.q-d;M2=(w.M[0]-gx,w.M[1]-gy)
        if (q2,M2) not in w.cache:S,_,_=states(o,w.m,q2,M2);w.cache[q2,M2]=(S,{s:i for i,s in enumerate(S)})
        S2,ix=w.cache[q2,M2];r,c,x=[],[],[];mv={}
        for i,(k,a,b) in enumerate(o.L):
            t=o.ix.get((k-d,a-gx,b-gy))
            if t is not None:
                v=num(k,k-d,kind,gx,gy,a-gx,b-gy)
                if abs(v)>1e-14:mv[i]=(t,v)
        back=defaultdict(list);[back[t].append(i) for i,(t,v) in mv.items()]
        sea_diag=sum(mv[i][1] for i in mv if mv[i][0]==i and w.base>>i&1)
        for j,s in enumerate(w.S):
            up=bits(s&~w.base);ho=bits(w.base&~s);src=set(up)
            for h in ho:src.update(i for i in back.get(h,[]) if s>>i&1)
            for i in src:
                if i in mv:
                    t,v=mv[i]
                    if t==i:continue
                    if not s>>t&1:
                        z=s&~(1<<i)|1<<t;u=ix.get(z)
                        if u is not None:r.append(u);c.append(j);x.append(v*between(s,i,t))
            if d==0 and gx==gy==0:
                g=sea_diag+sum(mv[i][1] for i in up if i in mv and mv[i][0]==i)-sum(mv[i][1] for i in ho if i in mv and mv[i][0]==i)
                if abs(g)>1e-14:r.append(ix[s]);c.append(j);x.append(g)
        return csr_matrix((x,(r,c)),(len(S2),w.n))
    def push(w):# the part of (x0)^q that adds q, seen along its largest position
        o=w.o;y=np.zeros(w.n);A=lambda i,s:None
        for i in bits(w.base):
            k,a,b=o.L[i];v=1.;c=(k,a,b)
            for _ in range(w.q):n=(c[0]+1,c[1]+1,c[2]+1);v*=num(c[0]+1,c[0],1,1,1,c[1],c[2]);c=n
            t=o.ix[c]
            if not w.base>>t&1:y[w.ix[w.base&~(1<<i)|1<<t]]+=v*between(w.base,i,t)
        return y/np.linalg.norm(y)
    def reader(w,number):# the joint spots of the raised places, if there are 'number' of them, integrated over everything else. Returned as the means of U_j(x.y) over pairs
        idx=np.nonzero(w.pairs==number)[0];top=2*(w.m+w.q);o=w.o;G=defaultdict(list)
        for i in idx:
            s=w.S[i];up=bits(s&~w.base)
            for a,b in it.combinations(up,2):rest=s&~(1<<a)&~(1<<b);G[rest].append((i,a,b,between(s|1<<a|1<<b,a,b)))
        T=[defaultdict(float) for _ in range(top+1)];mem={}
        def el(a,b,c,d):# <ab| (j+1) U_j |cd> for all j
            key=(a,b,c,d)
            if key not in mem:
                (ka,xa,ya),(kb,xb,yb),(kc,xc,yc),(kd,xd,yd)=[o.L[z] for z in key];gx,gy=xa-xc,ya-yc;v=np.zeros(top+1)
                if xd-xb==gx and yd-yb==gy:
                    for j in range(max(abs(gx),abs(gy),abs(ka-kc),abs(kb-kd)),min(ka+kc,kb+kd,top)+1):
                        if (j+gx)%2==0 and (j+ka+kc)%2==0:v[j]=num(ka,kc,j,gx,gy,xc,yc)*num(kd,kb,j,gx,gy,xb,yb)
                mem[key]=v
            return mem[key]
        R,C,X=[],[],[]
        for rest,L in G.items():
            for (i,a,b,e) in L:
                for (j,c,d,g) in L:
                    v=e*g*(el(a,b,c,d)-el(a,b,d,c))
                    if abs(v).max()>1e-14:R.append(i);C.append(j);X.append(v)
        X=np.array(X);return [csr_matrix((X[:,j]/(j+1),(R,C)),(w.n,w.n)) for j in range(top+1)]
def curve(c,s):# the density over s from the means of U_j
    t=np.arccos(s);return 2/np.pi*np.sqrt(1-s*s)*sum(v*np.sin((j+1)*t)/np.sin(t) for j,v in enumerate(c))
S_=np.linspace(-.9999,.9999,4001);TH=np.arccos(S_)
def blind(l,r):# two raised places in the shells l and r, evenly mixed and not alike
    U=lambda k:np.sin((k+1)*TH)/np.sin(TH)/(k+1);return 2/np.pi*np.sin(TH)*(1-U(l)*U(r))*(1. if l!=r else (l+1)**2/((l+1)**2-1.))
def cap(N):# the angle that holds the room of four places
    a=np.linspace(0,np.pi,200001);return float(a[np.searchsorted((a-np.sin(a)*np.cos(a))/np.pi,4/N)])
def film(j):
    m,name,lam=j;t0=time.time();kinds=(1,) if name=='one half' else tuple(range(m+1));w=World(m,3,kinds,lam*SHELL(m)/4);N=w.N;y=w.push();T=np.linspace(0,12,61);Y=[y]
    for _ in T[1:]:Y.append(expm_multiply(-1j*.2*w.H,Y[-1]))
    P=np.array([[(abs(z[w.pairs==n])**2).sum() for n in(1,2,3)] for z in Y]);R=w.reader(2);C=np.mean([[np.vdot(z,r@z).real for r in R] for z in Y[20:]],0);p=curve(C,S_)/C[0];two=np.array([sorted(w.o.L[i][0] for i in bits(q&~w.base))==[m+1,m+2] for q in w.S]);a=float(np.sum([(abs(z[two&(w.pairs==2)])**2).sum() for z in Y[20:]])/np.sum([(abs(z[w.pairs==2])**2).sum() for z in Y[20:]]));n0=a*blind(m+1,m+2)+(1-a)*blind(m+1,m+1);c=math.cos(cap(N));f=lambda g,near:float(np.trapezoid(np.where(S_>c if near else S_<-c,g,0),S_));V=(w.H-diags(w.E))@y
    return dict(places=N,law=name,strength=lam,states=w.n,second_most=float(P[:,1].max()),second_late=float(P[20:,1].mean()),third_late=float(P[20:,2].mean()),begins_as_t2_times=float((abs(V[w.pairs==2])**2).sum()),in_two_shells=a,room_of_four_degrees=math.degrees(cap(N)),near=f(p,1),opposite=f(p,0),blind_near=f(n0,1),blind_opposite=f(n0,0),mean_likeness=float(np.trapezoid(p*S_,S_)),blind_likeness=float(np.trapezoid(n0*S_,S_)),curve=curve(C,np.linspace(-.95,.95,20)).tolist()/C[0]+0. if False else (curve(C,np.linspace(-.95,.95,20))/C[0]).round(4).tolist(),seconds=time.time()-t0)
LAWS=[('any number',1.),('one half',1.),('any number',-1.),('one half',-1.)]
if __name__=='__main__' and ARG[1]=='check':
    s=np.linspace(-.999,.999,9)
    for m,lam,kinds,want in((1,5/4.,(1,),None),(2,14/4.,(1,),None),(2,14/4.,(0,1,2),None)):
        t0=time.time();w=World(m,2,kinds,lam);y=w.push();Y=[y]
        for _ in range(60):Y.append(expm_multiply(-1j*.2*w.H,Y[-1]))
        P=[float((abs(z[w.pairs==2])**2).sum()) for z in Y];Rd=w.reader(2);z=Y[20];c=[np.vdot(z,r@z).real for r in Rd];print('places',w.N,'kinds',kinds,'states',w.n,'| second pair, largest %.6f'%max(P),'| two raised places: weight %.6f against %.6f'%(c[0],P[20]),'| odd means',np.round(np.abs(c[1::2]).max(),12),'| curve',np.round(curve(c,s)/c[0],3),round(time.time()-t0,1),'s')
    print('the page before: 5 places 0.454730 and 14 places 0.778016')
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(film,[(3,*a) for a in LAWS],chunksize=1)
    json.dump(A,open(f'{HERE}/both_in_one_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A={(a['law'],a['strength']):a for a in json.load(open(f'{HERE}/both_in_one_runs.json'))};a,h=A['any number',1.],A['one half',1.];say=lambda y,n:'yes' if y else 'no' if n else 'not decided';d=lambda x:x['near']-x['opposite']
    V=dict(a_second_place_is_set_in_motion=say(a['second_late']>=.1,a['second_late']<=.02),it_is_near_the_first=say(a['near']>=1.25*a['blind_near'] and a['near']>=1.25*a['opposite'],a['near']<=a['blind_near'] or a['near']<=a['opposite']),it_takes_the_free_number=say(d(a)>=1.5*d(h),d(a)<=1.1*d(h)))
    json.dump(dict(verdicts=V,near_over_blind={f'{k[0]}, {k[1]:+.0f}':x['near']/x['blind_near'] for k,x in A.items()},near_over_opposite={f'{k[0]}, {k[1]:+.0f}':x['near']/x['opposite'] for k,x in A.items()}),open(f'{HERE}/both_in_one.json','w'),indent=1);print(json.dumps(V,indent=1))
    for x in A.values():print({k:(round(v,4) if isinstance(v,float) else v) for k,v in x.items()})
if __name__=='__main__' and ARG[1]=='pilot':
    for a in LAWS:print({k:(round(v,4) if isinstance(v,float) else v) for k,v in film((2,*a)).items()},flush=True)
if __name__=='__main__' and ARG[1]=='size':
    t0=time.time();S,n,_=states(Orb(6),3,3,(3,3));print('30 places: states',len(S),np.bincount(n),round(time.time()-t0,1),'s')
