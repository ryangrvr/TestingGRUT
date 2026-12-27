"""The frozen test of LIGHT.md.
python light.py scratch check     against all states of small spaces, a minute
python light.py scratch run       about 45 minutes on four cores
python light.py scratch score     once; writes light.json"""
import sys,os,json,pickle,subprocess,time
import numpy as np
from collections import defaultdict,deque
from itertools import product
from multiprocessing import Pool
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import least_squares
from scipy.spatial import ConvexHull
HERE=os.path.dirname(os.path.abspath(__file__));OUT,MODE=os.path.abspath(sys.argv[1]),sys.argv[2];COST=.6;V={448:80,963:160,2010:320}
def sphere(m,seed):x=np.random.default_rng(seed).normal(size=(m,4));return ConvexHull(x/np.linalg.norm(x,axis=1)[:,None]).simplices.tolist()
def space(C):# walls between cells, and around each link the ring of walls
    tri=defaultdict(list)
    for c,q in enumerate(C):
        for j in range(4):tri[tuple(sorted(q[:j]+q[j+1:]))].append(c)
    walls=[(a,d) for a,d in tri.values()];nb=defaultdict(dict)
    for i,(t,(a,d)) in enumerate(tri.items()):nb[a][t]=(d,i,1);nb[d][t]=(a,i,-1)
    rings=[];seen=set()
    for c,q in enumerate(C):
        for i in range(4):
            for j in range(i):
                e=tuple(sorted((q[i],q[j])))
                if e in seen:continue
                seen.add(e);r=[];cur=c;w=next(v for v in q if v not in e)
                while True:
                    d,k,s=nb[cur][tuple(sorted((*e,w)))];r.append((k,s));cur=d;w=next(v for v in C[d] if v not in e and v!=w)
                    if cur==c:break
                rings.append(r)
    return len(C),walls,rings
D4=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
def grid(L):# the diamond grid
    at={};P=[]
    for x in product(range(L),repeat=3):
        for f in((0,0,0),(0,2,2),(2,0,2),(2,2,0)):
            for s in(0,1):p=tuple((4*u+w+s)%(4*L) for u,w in zip(x,f));at[p]=len(P);P.append((p,s))
    walls=[];W={};go=lambda p,d,g:tuple((u+g*w)%(4*L) for u,w in zip(p,d));way=[]
    for i,(p,s) in enumerate(P):
        if s==0:
            for k,d in enumerate(D4):W[i,k]=len(walls);walls.append((i,at[go(p,d,1)]));way.append(k)
    rings=[]
    for i,(p,s) in enumerate(P):
        if s==0:
            for a,q,c in((0,1,2),(0,1,3),(0,2,3),(1,2,3)):
                x=p;r=[]
                for k,g in((a,1),(q,-1),(c,1),(a,-1),(q,1),(c,-1)):
                    if g>0:r.append((W[at[x],k],1));x=go(x,D4[k],1)
                    else:x=go(x,D4[k],-1);r.append((W[at[x],k],-1))
                rings.append(r)
    return len(P),walls,rings,np.array([D4[k] for k in way])
def start(n,walls,seed,flow=None):# closed walks through all walls, then many closed lines turned round; on the grid until nothing flows through it on the whole
    nb=[[] for _ in range(n)];s=np.zeros(len(walls),int)
    for i,(a,d) in enumerate(walls):nb[a].append((i,d,1));nb[d].append((i,a,-1))
    for c in range(n):
        while True:
            x=c;go=False
            while True:
                q=[z for z in nb[x] if not s[z[0]]]
                if not q:break
                i,y,g=q[0];s[i]=g;x=y;go=True
            if not go:break
    rng=np.random.default_rng(seed)
    for t in range(10**6):
        if t>=4000 and (flow is None or not (s@flow).any()):return s
        x=rng.integers(n);path=[];at={x:0}
        while True:
            o=[(i,y) for i,y,g in nb[x] if s[i]*g>0];i,y=o[rng.integers(2)];path.append(i);x=y
            if x in at:s[path[at[x]:]]*=-1;break
            at[x]=len(path)
def text(walls,rings,s):return '\n'.join(f'{len(r)} '+' '.join(f'{w} {x}' for w,x in r) for r in rings)+'\n'+' '.join(map(str,s))+'\n'
def shapes(n,walls,rings,s,k,skip):# the slowest ripples of a medium in which a ring counts by how readily it turns by chance, times its length, over how far out of balance it usually is
    P=np.array([x.split() for x in subprocess.run([f'{OUT}/rates','20000','5'],input=f'{len(rings)} {len(walls)}\n'+text(walls,rings,s),capture_output=True,text=True).stdout.splitlines()],float);L=np.array([len(r) for r in rings]);K=P[:,0]*L/P[:,1];K/=K.mean();m=len(walls)
    C=coo_matrix((np.concatenate([[x for _,x in r] for r in rings])*np.repeat(np.sqrt(K),L),(np.repeat(np.arange(len(rings)),L),np.concatenate([[w for w,_ in r] for r in rings]))),shape=(len(rings),m)).tocsc();D=coo_matrix(([1.]*m+[-1.]*m,([a for a,_ in walls]+[d for _,d in walls],list(range(m))*2)),shape=(n,m)).tocsc();e,v=eigsh((C.T@C+40*D.T@D).tocsc(),k=k+skip,sigma=-1e-3,which='LM');i=np.argsort(e)[skip:];return np.sqrt(np.maximum(e[i],0)),v[:,i].T
def simulate(walls,rings,s,A,fam,costs,beta,moves,seed,step=.5,every=100,bins=10,settle=None):
    o=subprocess.run([f'{OUT}/light',str(beta),'.1',str(moves//5 if settle is None else settle),str(moves),str(every),str(bins),str(seed),str(step),*map(str,costs)],input=f'{len(rings)} {len(walls)} {len(A)}\n'+text(walls,rings,s)+'\n'.join(' '.join(f'{x:.9g}' for x in a) for a in A)+'\n'+' '.join(map(str,fam))+'\n',capture_output=True,text=True);assert not o.returncode,o.returncode
    G={v:[] for v in costs};E={v:[] for v in costs};M={};I={}
    for l in o.stdout.splitlines():
        x=l.split()
        if x[0]=='g':v=float(x[1]);E[v].append(float(x[2]));G[v].append(np.array(x[4:],float).reshape(max(fam)+1,-1))
        elif x[0]=='m':M[float(x[1])]=np.array(x[4:],float);I[float(x[1])]=(float(x[2]),float(x[3]))
    return {v:np.array(E[v]) for v in costs},{v:np.array(G[v]) for v in costs},M,I
def model(p,t,u,B):# one ripple of pitch w in an open span of time B: straight, and by way of the two ends
    a,w,r=np.exp(p[0]),np.exp(p[1]),np.tanh(p[2]);d=abs(t-u);s=t+u;return a*(np.exp(-w*d)+r*np.exp(-w*s)+r*np.exp(-w*(2*B-s))+r*r*np.exp(-w*(2*B-d)))/(1-r*r*np.exp(-2*w*B))
def pitch(G,B,skip=1.):# G: runs' bins x pairs of times. Times closer than `skip` hold faster things and are left out
    J=int((np.sqrt(8*G.shape[1]+1)-1)/2);t,u=np.triu_indices(J);h=B/(J-1);t,u=t*h,u*h;k=abs(t-u)>=skip-1e-9;m=G.mean(0);e=G.std(0,ddof=1)/len(G)**.5+1e-12;t,u=t[k],u[k]
    f=lambda y:least_squares(lambda p:(model(p,t,u,B)-y)/e[k],[np.log(y.max()),np.log(.2),.3]);return np.exp(f(m[k]).x[1])
#        name, size, span of time, histories side by side, moves
PLAN=[('space',448,12,9,2000000),('grid',4,8,12,700000),('space',963,14,14,2000000),('grid',6,10,20,900000),('space',2010,18,20,2000000)]
def go(j):
    (what,size,beta,K,moves),k=j;t=time.time();costs=[round(float(x),4) for x in np.linspace(1,COST,K)]
    if what=='grid':n,walls,rings,way=grid(size);s=start(n,walls,k,way);f,A=shapes(n,walls,rings,s,36,3);fam=[0]*12+[1]*24
    else:n,walls,rings=space(sphere(V[size],9600+k//2));s=start(n,walls,k);f,A=shapes(n,walls,rings,s,52,0);fam=[0]*6+[1]*16+[2]*30
    E,G,M,I=simulate(walls,rings,s,A,fam,costs,beta,moves,2700+k);return dict(what=what,size=size,which=k//2 if what=='space' else 0,beta=beta,cells=n,rings=len(rings),f=f,fam=fam,E={v:E[v] for v in(1.,COST)},G={v:G[v] for v in(1.,COST)},M={v:M[v] for v in(1.,COST)},least_trades=min(i[1] for v,i in I.items() if v!=COST),seconds=time.time()-t)
def score():
    R=pickle.load(open(f'{OUT}/runs.pkl','rb'));T={};fit=lambda x,y:np.polyfit(np.log(x),np.log(y),1)[0]
    for v in(1.,COST):
        for what in('grid','space'):
            rows=[];boot=[]
            for size in dict.fromkeys(r['size'] for r in R if r['what']==what):
                for w in sorted({r['which'] for r in R if (r['what'],r['size'])==(what,size)}):
                    q=[r for r in R if (r['what'],r['size'],r['which'])==(what,size,w)];g=np.array(q[0]['fam']);F=[float(np.sqrt((q[0]['f'][g==i]**2).mean())) for i in range(g.max()+1)];X=np.concatenate([r['G'][v] for r in q]);n=len(X);P=[pitch(X[:,i],q[0]['beta']) for i in range(len(F))];J=np.array([[pitch(np.delete(X[:,i],slice(b,None,10),0),q[0]['beta']) for i in range(len(F))] for b in range(10)]);rows.append(dict(size=size,which=w,on_paper=F,pitch=[float(x) for x in P],error=[float(x) for x in J.std(0)*3],speed=[float(a/c) for a,c in zip(P,F)],families=float(fit(F,P)),families_error=float(np.std([fit(F,y) for y in J])*3),energy=[float(r['E'][v].mean()/r['rings']) for r in q],how_fixed=[float((r['M'][v]**2).mean()) for r in q],two_runs_alike=float((q[0]['M'][v]*q[1]['M'][v]).mean()),least_trades=min(r['least_trades'] for r in q)));boot.append((F[0],P[0],J[:,0]))
            x=[b[0] for b in boot];p=fit(x,[b[1] for b in boot]);rng=np.random.default_rng(3);e=np.std([fit(x,[b[1]+3*b[2].std()*rng.normal() for b in boot]) for _ in range(2000)]);T[f'{what}, cost {v:g}']=dict(size_power=float(p),its_error=float(e),rows=rows)
    a=T[f'space, cost {COST:g}'];c=T['space, cost 1'];g=T[f'grid, cost {COST:g}'];big=[r for r in a['rows'] if r['size']==2010];settled=all(max(r['how_fixed'])<=.05 and abs(r['energy'][0]-r['energy'][1])<=.004 for r in a['rows']);wave=lambda p:.75<=p<=1.35
    C={'the grid gives light':wave(g['size_power']),'chances are too slow':c['size_power']>=1.6,'the runs have settled':settled};fam=float(np.mean([r['families'] for r in big]));p=a['size_power'];ans='light' if wave(p) and wave(fam) else 'too slow' if p>=1.6 else 'jammed' if p<=.5 else 'not decided'
    R=dict(verdict='nothing is said: a control failed' if not all(C.values()) else ans,controls=C,size_power=p,its_error=a['its_error'],family_power_at_the_largest=fam,tables=T);json.dump(R,open(f'{HERE}/light.json','w'),indent=1);print(json.dumps({k:R[k] for k in R if k!='tables'},indent=1))
    for k,t in T.items():
        print(k,'| power with size',round(t['size_power'],2),'+-',round(t['its_error'],2))
        for r in t['rows']:print('   ',r['size'],r['which'],'on paper',np.round(r['on_paper'],3),'pitch',np.round(r['pitch'],4),'+-',np.round(r['error'],4),'speed',np.round(r['speed'],3),'families',round(r['families'],2),'+-',round(r['families_error'],2),'| energy',np.round(r['energy'],4),'fixed',np.round(r['how_fixed'],4),'alike',round(r['two_runs_alike'],4),'trades',r['least_trades'])
def check():# all states of small spaces that turning rings can reach
    rng=np.random.default_rng(4);y=[]
    for m,seed in((6,6),(7,5),(8,3)):
        n,walls,rings=space(sphere(m,seed));s0=tuple(start(n,walls,0).tolist());A=rng.normal(size=(2,len(walls)));id={s0:0};q=deque([s0]);T=[]
        while q:
            s=q.popleft()
            for r in rings:
                if abs(sum(x*s[w] for w,x in r))==len(r):
                    t=list(s)
                    for w,_ in r:t[w]=-t[w]
                    t=tuple(t)
                    if t not in id:id[t]=len(id);q.append(t)
                    T.append((id[s],id[t]))
        N=len(id);C=[1.,.75,.5,.25,0.];B=4.;h=1.;E,G,M,_=simulate(walls,rings,s0,A,[0,1],C,B,1500000,5,step=h,every=20,bins=20,settle=20000);O=np.array(list(id));ts=np.arange(0,B+.1,h);J,U=np.triu_indices(len(ts))
        for v in(1.,.5,0.):
            H=np.zeros((N,N))
            for i,j in T:H[i,j]-=1;H[i,i]+=v
            e,Z_=np.linalg.eigh(H);u=Z_.T@np.ones(N);K=lambda x:np.exp(-x*(e-e[0]));Z=(u*K(B)*u).sum()
            for a in range(2):D=Z_.T@((O@A[a])[:,None]*Z_);ex=np.array([(u*K(ts[i]))@D@(K(ts[j]-ts[i])*(D@(K(B-ts[j])*u))) for i,j in zip(J,U)])/Z;z=G[v][:,a];y+=list((z.mean(0)-ex)/(z.std(0,ddof=1)/20**.5))
            print(n,'cells',N,'states, cost',v,'worst miss so far, in errors',round(float(np.abs(y).max()),1),'usual miss',round(float(np.sqrt(np.mean(np.square(y)))),2),flush=True)
if __name__=='__main__':
    os.makedirs(OUT,exist_ok=True)
    for o in('light','rates'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{o}.cpp'],check=True)
    if MODE=='check':check()
    if MODE=='run':
        R=[]
        with Pool(4) as p:
            for r in p.imap(go,[(j,k) for j in PLAN for k in range(4)],chunksize=1):R.append(r);pickle.dump(R,open(f'{OUT}/runs.pkl','wb'));print(r['what'],r['size'],round(r['seconds']),'s',flush=True)
        print('done',flush=True)
    if MODE=='score':score()
