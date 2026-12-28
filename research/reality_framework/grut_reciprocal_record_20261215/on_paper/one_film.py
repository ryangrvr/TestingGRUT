"""One world that grows, writes and remembers. For ONE_FILM.md.
Links carry an arrow and move. Every place gives to two and receives from two. The one law: every place hears the same music, and on average as loud as it is in the kind of space whose music was given. Ten places begin with a direction. Every new place is born with none.
python one_film.py run      the frozen test, some minutes on four cores; writes one_film_runs.json
python one_film.py score    once; writes one_film.json"""
import sys,os,time,json
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x','n'];import hear_alike as H;np=H.np
from scipy.sparse.csgraph import dijkstra
from multiprocessing import Pool
TS=np.array(H.TS);REST=.17*4# restlessness of the directions, as in tones_remember.py
def hops(A):D=dijkstra(A,unweighted=True);return float(D[D>0].mean()) if np.isfinite(D).all() else 99.
def mixed(A,rng):# the same number of neighbours, partners at random
    n=len(A);e=[(a,b) for a in range(n) for b in range(a) if A[a,b]];S={frozenset(x) for x in e}
    for _ in range(20*len(e)):
        i,k=rng.integers(len(e),size=2);(a,b),(c,d)=e[i],e[k]
        if rng.random()<.5:c,d=d,c
        if len({a,b,c,d})==4 and frozenset((a,d)) not in S and frozenset((c,b)) not in S:S-={frozenset(e[i]),frozenset(e[k])};e[i],e[k]=(a,d),(c,b);S|={frozenset(e[i]),frozenset(e[k])}
    B=np.zeros((n,n));[B.__setitem__(x,1) or B.__setitem__(x[::-1],1) for x in e];return B
def reader(R):R=np.array(R);o=np.argsort(1/R[:,6]);x=1/R[o,6];return lambda n,k=slice(0,6):np.array([np.interp(1/n,x,R[o,i]) for i in range(9)])[k]
MUSIC={k:reader(v) for k,v in json.load(open(f'{HERE}/one_film_music.json')).items()}# how loud real spaces are, at six heights of pitch, and how many steps apart their places are. Averages over sixteen of each size
class World:
    def __init__(s,links,law,kind):
        s.L=[tuple(x) for x in links];s.n=1+max(max(x) for x in s.L);s.law=law;s.M=MUSIC[kind];s.A=np.zeros((s.n,)*2)
        for a,b in s.L:s.A[a,b]=s.A[b,a]=1
        s.E=s.cost()
    def cost(s):
        if s.law=='none':return 0.
        w,U=np.linalg.eigh(np.diag(s.A.sum(1))-s.A);K=(U*U)@np.exp(-np.outer(w,TS));m=K.mean(0);alike=((K/m-1)**2).sum();return float(alike+(s.n*((m/s.M(s.n)-1)**2).sum() if s.law=='music' else 0.))
    def move(s,T,rng):# two links that lie near each other change partners. Each place goes on giving to two and receiving from two
        i=rng.integers(len(s.L));a,b=s.L[i]
        if rng.random()<.8:v=np.nonzero(s.A[b])[0];v=v[rng.integers(len(v))];q=[j for j,(c,d) in enumerate(s.L) if (c==v or d==v) and j!=i];j=q[rng.integers(len(q))]
        else:j=rng.integers(len(s.L))
        c,d=s.L[j];A=s.A
        if len({a,b,c,d})<4 or A[a,d] or A[c,b]:return
        for x,y,v in((a,b,0),(c,d,0),(a,d,1),(c,b,1)):A[x,y]=A[y,x]=v
        E=s.cost()
        if E<=s.E or rng.random()<np.exp((s.E-E)/T):s.E=E;s.L[i],s.L[j]=(a,d),(c,b)
        else:
            for x,y,v in((a,d,0),(c,b,0),(a,b,1),(c,d,1)):A[x,y]=A[y,x]=v
    def grow(s,rng):# a new place comes to lie between two links that are near each other
        while 1:
            i=rng.integers(len(s.L));a,b=s.L[i];v=np.nonzero(s.A[a]+s.A[b])[0];v=v[(v!=a)&(v!=b)];v=v[rng.integers(len(v))];q=[j for j,(c,d) in enumerate(s.L) if (c==v or d==v) and len({a,b,c,d})==4]
            if q:break
        j=q[rng.integers(len(q))];c,d=s.L[j];y=s.n;s.n+=1;B=np.zeros((s.n,)*2);B[:y,:y]=s.A;s.A=B
        for x,z,v in((a,b,0),(c,d,0),(a,y,1),(y,b,1),(c,y,1),(y,d,1)):s.A[x,z]=s.A[z,x]=v
        s.L[i]=(a,y);s.L[j]=(c,y);s.L+=[(y,b),(y,d)];s.E=s.cost()
def begin(rng,n=10):
    while 1:
        p=[rng.permutation(n) for _ in range(2)];L=[(i,int(q[i])) for q in p for i in range(n)];S={frozenset(x) for x in L}
        if len(S)==2*n and all(len(x)==2 for x in S):return L
def follow(s,A,rng):# one round: every place follows its neighbours, but not strictly. s: worlds, places, direction
    for part in np.array_split(rng.permutation(len(A)),8):
        h=np.einsum('ij,rjk->rik',A[part],s,optimize=True)/REST;h=h+1e-9;N=np.linalg.norm(h,axis=-1);u=rng.random(N.shape);z=np.clip(1+np.log(u+(1-u)*np.exp(-2*N))/N,-1,1);e=h/N[...,None];r=rng.normal(size=e.shape);r-=(r*e).sum(-1,keepdims=True)*e;r/=np.linalg.norm(r,axis=-1,keepdims=True)+1e-12;s[:,part]=z[...,None]*e+np.sqrt(1-z*z)[...,None]*r
    return s
unit=lambda m:m/np.linalg.norm(m,axis=-1,keepdims=True)
def keeps(s,A,rng,world=None,cap=500):# rounds until half of what it now holds is lost. If the world is given, its links go on moving
    s=s.copy();ref=unit(s.mean(1));c=[]
    for t in range(1,cap+1):
        if world is not None:
            for _ in range(max(1,world.n//20)):world.move(.02,rng)
            A=world.A
        s=follow(s,A,rng);c.append(float((unit(s.mean(1))*ref).sum(-1).mean()))
        if len(c)>4 and np.mean(c[-4:])<.5:break
    return t
SIZES=(40,80,160);PER=250;BUD=.2
def film(j):
    law,kind,seed,top,way=j;t=time.time();rng=np.random.default_rng(seed);w=World(begin(rng),law,kind);R=40;s=np.zeros((R,10,3));s[...,2]=1;out=[];due=1.
    while w.n<top:
        w.grow(rng);due-=1;s=np.concatenate([s,unit(rng.normal(size=(R,1,3)))],1)
        for k in range(PER if law!='none' else 0):w.move(.1*(1-.8*k/PER),rng)
        if law=='none':[w.move(1.,rng) for _ in range(PER)]
        while due<1:# a round for all places. How many are born in it: one, or one for every five that are there
            s=follow(s,w.A,rng);due+=1. if way=='one by one' else BUD*w.n
        if w.n in SIZES:
            r,q=w.M(w.n,slice(7,9));h=hops(w.A);new=unit(s[:,10:].mean(1));keep=World(w.L,law,kind);A=H.sized(getattr(H,kind),w.n,rng).astype(float);x=np.zeros((R,len(A),3));x[...,2]=1
            for _ in range(20):x=follow(x,A,rng)
            out.append(dict(places=w.n,cost=w.E/w.n,hops=h,real=float(r),network=float(q),written=float(new[...,2].mean()),keeps=keeps(s,w.A,rng,keep),real_keeps=keeps(x,A,rng)))
    return dict(law=law,kind=kind,seed=seed,way=way,sizes=out,seconds=time.time()-t)
JOBS=[('music',k,s,160,'everywhere') for s in range(9801,9805) for k in('solid','sheet')]+[('music','solid',s,160,'one by one') for s in(9811,9812,9813)]+[('alike','solid',s,160,'everywhere') for s in(9821,9822,9823)]+[('none','solid',s,160,'everywhere') for s in(9831,9832,9833)]
if __name__=='__main__' and ARG[1]=='run':
    with Pool(4) as p:A=p.map(film,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/one_film_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/one_film_runs.json'));m=lambda x:float(np.mean(x));T={}
    for law,kind,way in dict.fromkeys((a['law'],a['kind'],a['way']) for a in A):
        g=[a['sizes'] for a in A if (a['law'],a['kind'],a['way'])==(law,kind,way)];T[f'{law}, {kind}, {way}']={str(n):dict(hops=m([x[i]['hops'] for x in g]),real=g[0][i]['real'],network=g[0][i]['network'],between=m([(x[i]['hops']-x[i]['network'])/(x[i]['real']-x[i]['network']) for x in g]),written=m([x[i]['written'] for x in g]),keeps=m([x[i]['keeps'] for x in g]),real_keeps=m([x[i]['real_keeps'] for x in g])) for i,n in enumerate(SIZES)}
    so,sh,ob,al,no=[T[k]['160'] for k in('music, solid, everywhere','music, sheet, everywhere','music, solid, one by one','alike, solid, everywhere','none, solid, everywhere')];first=[T[k]['40'] for k in('music, solid, everywhere','music, sheet, everywhere')]
    space='yes' if min(so['between'],sh['between'])>=.5 and max(al['between'],no['between'])<.2 else 'no' if max(so['between'],sh['between'])<.25 else 'not decided';writes='yes' if so['written']>=.3 and so['written']>=2*ob['written'] else 'no' if so['written']<.1 else 'not decided';q=[x['keeps']/x['real_keeps'] for x in(so,sh)];grows=[x['keeps']/y['keeps'] for x,y in zip((so,sh),first)];keeps='yes' if all(.67<=a<=1.5 for a in q) and min(grows)>=1.8 else 'no' if max(q)<.4 else 'not decided'
    V='one film' if (space,writes,keeps)==('yes','yes','yes') else 'two films' if space=='no' else 'not decided';json.dump(dict(verdict=V,becomes_a_space=space,writes=writes,keeps=keeps,keeps_over_real=q,keeps_grows_by=grows,the_rule_alone_is_enough=al['between']>=.5,table=T),open(f'{HERE}/one_film.json','w'),indent=1);print(V,'| space',space,'| writes',writes,'| keeps',keeps,q,grows)
    for k,v in T.items():print(k,*['\n   '+n+' '+' '.join(f'{a} {b:.2f}' for a,b in x.items()) for n,x in v.items()])
