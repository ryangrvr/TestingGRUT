"""A road that was tried and did not hold. For WHAT_A_PLACE_HOLDS.md, section 2. Places hold a turn, a direction or a phase. Links join like with like, by the sum over all turns up to a last one. No two places may be alike. In the first rounds it looks like a space. Later the shortcuts come.    python two_roads_pilot.py         the first rounds\npython two_roads_pilot.py long    left alone for longer, from two opposite starts"""
import sys,os,time;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));LONG='long' in sys.argv;sys.argv=['x','n'];import one_film as o;np=o.np
from scipy.sparse.csgraph import connected_components
# D: how many numbers it takes to say what a place holds. 1 a phase, 2 a direction, 3 a turn
SH={3:lambda L:(L+1)*(L+2)*(2*L+3)//6,2:lambda L:(L+1)**2,1:lambda L:2*L+1}
def kern(D,L):# the sum over all shells up to L, 1 for a place with itself
    N=SH[D](L);k=np.arange(L+1)
    if D==3:
        g=lambda c:np.where(1-abs(c)>1e-9,0,0)
        def f(c):
            t=np.arccos(np.clip(c,-1,1));s=np.maximum(np.sin(t),1e-7);return ((k+1)*np.sin((k+1)*np.maximum(t,1e-7)[...,None])).sum(-1)/s/N
    elif D==2:
        def f(c):
            c=np.clip(c,-1,1);a=np.ones_like(c);b=c;s=a.copy()
            for l in range(1,L+1):s=s+(2*l+1)*b;a,b=b,((2*l+1)*c*b-l*a)/(l+1)
            return s/N
    else:
        def f(c):t=np.arccos(np.clip(c,-1,1));return (1+2*np.cos(k[1:]*t[...,None]).sum(-1))/N
    return N,f
class W:
    def __init__(w,D,L,rng,apart=True,feel=True):
        w.D=D;w.N,w.f=kern(D,L);w.apart=apart;w.feel=feel;n=w.N;x=rng.normal(size=(n,D+1));w.x=x/np.linalg.norm(x,axis=1)[:,None]
        w.L=[(a,b) for a,b in o.begin(rng,10)];g=o.World(w.L,'none','solid')
        while g.n<n:g.grow(rng)
        for _ in range(40*n):g.move(1.,rng)
        w.L=g.L;w.A=g.A;w.K=w.f(w.x@w.x.T);np.fill_diagonal(w.K,1.);w.fresh()
    def fresh(w):w.I=np.linalg.inv(w.K+1e-10*np.eye(w.N))
    def places(w,rng,step):
        n=w.N
        for i in rng.permutation(n):
            y=w.x[i]+step*rng.normal(size=w.D+1);y/=np.linalg.norm(y);k=w.f(w.x@y);k[i]=1.;d=0.
            if w.feel:nb=np.nonzero(w.A[i])[0];d+=(np.log(k[nb]**2+1e-300)-np.log(w.K[i,nb]**2+1e-300)).sum()
            if w.apart:
                # new schur over old schur; inverse without i from the full inverse
                I=w.I;v=k.copy();v[i]=0;u=I@v;q=v@u-u[i]**2/I[i,i];r=(1-q)*I[i,i]
                if r<=1e-12:continue
                d+=np.log(r)
            if d>=0 or rng.random()<np.exp(d):
                w.x[i]=y
                if w.apart:
                    e=k-w.K[i];e[i]=0;B=w.I;Ue=B@e;ui=B[:,i].copy();# K' = K + e_i e^T + e e_i^T
                    M=np.array([[1+e@ui,e@Ue],[ui[i],1+Ue[i]]]);w.I=B-np.column_stack([ui,Ue])@np.linalg.solve(M,np.vstack([Ue,ui]))
                w.K[i]=k;w.K[:,i]=k
        if w.apart:w.fresh()
    def links(w,rng,m):
        A=w.A;L=w.L;K2=np.log(w.K**2+1e-300)
        for _ in range(m):
            i,j=rng.integers(len(L),size=2);a,b=L[i];c,d=L[j]
            if len({a,b,c,d})<4 or A[a,d] or A[c,b]:continue
            g=K2[a,d]+K2[c,b]-K2[a,b]-K2[c,d] if w.feel else 0.
            if g>=0 or rng.random()<np.exp(g):
                for x,y,v in((a,b,0),(c,d,0),(a,d,1),(c,b,1)):A[x,y]=A[y,x]=v
                L[i],L[j]=(a,d),(c,b)
def look(w):
    kind='sheet' if w.D==2 else 'solid';r,q=o.MUSIC[kind](w.N,slice(7,9));p=connected_components(w.A)[0];h=o.hops(w.A);l=o.H.tones(w.A);hk=np.exp(-o.TS[:,None]*l).mean(1);return dict(N=w.N,parts=p,hops=round(h,2),real=round(r,2),net=round(q,2),between=round((h-q)/(r-q),2),music=(hk/o.MUSIC[kind](w.N)).round(2).tolist(),sum=round(float(np.linalg.norm(w.x.sum(0))),2),link=round(float(np.mean([np.arccos(np.clip(w.x[a]@w.x[b],-1,1)) for a,b in w.L])),2))
def run(j):
    D,L,apart,feel,seed,sw=j;t=time.time();rng=np.random.default_rng(seed);w=W(D,L,rng,apart,feel);out=[]
    for s in range(sw):
        w.places(rng,.6*w.N**(-1/D)*2);w.links(rng,30*w.N)
        if s in(sw//2,sw-1):out.append(look(w))
    return j,out,round(time.time()-t)
def series(j):
    D,L,start,seed,sw=j;t=time.time();rng=np.random.default_rng(seed);w=W(D,L,rng,True,True);w.feel=False
    for _ in range(15):w.places(rng,1.2*w.N**(-1/D))# places alone first, so that no two are alike
    if start=='near':# links between the nearest, as far as two in and two out allow
        K=w.K;
        for T in np.geomspace(1,.02,30):
            for _ in range(20*w.N):
                i,k=rng.integers(len(w.L),size=2);a,b=w.L[i];c,d=w.L[k]
                if len({a,b,c,d})<4 or w.A[a,d] or w.A[c,b]:continue
                X=w.x@w.x.T if _==0 else X;g=(X[a,d]+X[c,b]-X[a,b]-X[c,d])/T*3
                if g>=0 or rng.random()<np.exp(g):
                    for x,y,v in((a,b,0),(c,d,0),(a,d,1),(c,b,1)):w.A[x,y]=w.A[y,x]=v
                    w.L[i],w.L[k]=(a,d),(c,b)
    w.feel=True;out=[]
    for s in range(sw):
        w.places(rng,1.2*w.N**(-1/D));w.links(rng,20*w.N)
        if s%5==4:q=look(w);out.append((q['between'],q['music'][3],q['parts'],q['sum']))
        if time.time()-t>50:break
    z=np.array(out,float);h=len(z)//4;return j,w.N,len(z)*5,[tuple(z[i*h:(i+1)*h].mean(0).round(2)) for i in range(4)],round(time.time()-t)
if __name__=='__main__' and LONG:
    with o.Pool(4) as p:
        for r in p.imap(series,[(3,6,'far',1,400),(3,6,'near',2,400),(2,11,'far',1,400),(2,11,'near',2,400)]):print(r[0],[tuple(map(float,x)) for x in r[3]],flush=True)# how far from a network to a real space, music at the fourth height over that of a real space, parts, length of the sum, in four stretches of time
    sys.exit()
if __name__=='__main__':
    J=[(3,4,True,True,1,60),(2,7,True,True,1,60),(1,27,True,True,1,60),(3,4,True,False,1,60),(3,4,False,True,1,60),(3,6,True,True,1,40),(2,11,True,True,1,40)]
    with o.Pool(4) as p:
        for r in p.imap(run,J):print(*r[0],'%ds'%r[2],*['\n   '+str(x) for x in r[1]],flush=True)
