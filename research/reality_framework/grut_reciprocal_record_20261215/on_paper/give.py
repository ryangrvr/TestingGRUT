"""The frozen test of GIVE.md.
python give.py scratch old check     against exact counts on small spaces, seconds
python give.py scratch old run       a few minutes on four cores. old: the scratch folder of longer.py
python give.py scratch old score     once; writes give.json"""
import sys,os,json,subprocess
import numpy as np
from itertools import product
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT,OLD,MODE=os.path.abspath(sys.argv[1]),os.path.abspath(sys.argv[2]),sys.argv[3];sys.argv=['larger.py',OLD,'none'];sys.path.insert(0,f'{HERE}/../records');import larger as l;b=l.b;V={**b.V,2010:320}
SIZES=(2010,4144,8300,16600);STEPS=400000000
def cells(line):# neighbours across the four walls
    x=list(map(int,line.split()));t={};N=[[None]*4 for _ in range(x[0])]
    for c in range(x[0]):
        q=x[1+4*c:5+4*c]
        for j in range(4):
            k=tuple(sorted(q[:j]+q[j+1:]))
            if k in t:d,i=t.pop(k);N[c][j]=d;N[d][i]=c
            else:t[k]=(c,j)
    assert not t;return N
def square(L):return [[(x+1)%L+L*y,(x-1)%L+L*y,x+L*((y+1)%L),x+L*((y-1)%L)] for y in range(L) for x in range(L)]
def diamond(L):
    at={};P=[]
    for x,y,z in product(range(L),repeat=3):
        for f in((0,0,0),(0,2,2),(2,0,2),(2,2,0)):
            for s in(0,1):p=tuple((4*u+w+s)%(4*L) for u,w in zip((x,y,z),f));at[p]=len(P);P.append((p,s))
    D=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1));return [[at[tuple((u+(d if not s else -d))%(4*L) for u,d in zip(p,e))] for e in D] for p,s in P]
def make(j):
    fam,n,i=j
    if fam=='ordinary space':return cells(b.sphere(V[n],9100+i))
    if fam=='our space, 24 kinds':return cells(open(f'{OLD}/both_24_{n}_{("crumpled","stretched")[i%2]}.txt').readlines()[-1-4*(i//2)])
    if fam=='control: a flat sheet':return square({2010:44,4144:64,8300:92,16600:128}[n])
    if fam=='control: the diamond grid':return diamond({2010:6,4144:8,8300:10,16600:13}[n])
JOBS=[(f,n,i) for n in reversed(SIZES) for f,m in(('ordinary space',4),('our space, 24 kinds',4),('control: a flat sheet',2),('control: the diamond grid',2)) for i in range(m)]
def field(N,far=None):# a field without mass on the same cells: its value r steps from its source, on average
    from scipy.sparse import csc_matrix;from scipy.sparse.linalg import splu;n=len(N);r=np.repeat(np.arange(n),4);A=csc_matrix((-np.ones(4*n),(r,np.array(N).ravel())),shape=(n,n))+csc_matrix((4*np.ones(n),(np.arange(n),np.arange(n))),shape=(n,n));lu=splu(A[1:,1:]);S={};W={}
    for s in np.random.default_rng(1).choice(n,24,replace=False):
        q=-np.ones(n)/n;q[s]+=1;g=np.zeros(n);g[1:]=lu.solve(q[1:]);g-=g.mean();d=np.full(n,-1);d[s]=0;h=[s]
        for x in h:
            for y in N[x]:
                if d[y]<0:d[y]=d[x]+1;h.append(y)
        for k in range(d.max()+1):m=d==k;S[k]=S.get(k,0)+g[m].sum();W[k]=W.get(k,0)+m.sum()
    return {k:S[k]/W[k] for k in S}
def go(j,steps=STEPS):
    N=make(j);t=f'{len(N)}\n'+'\n'.join(' '.join(map(str,x)) for x in N);o=subprocess.run([f'{OUT}/give',str(steps),str(2650000+j[1]*10+j[2]+len(j[0])*101)],input=t,capture_output=True,text=True);assert not o.returncode,o.returncode
    return j,[list(map(float,x.split())) for x in o.stdout.splitlines()],field(N),len(N)
def check():# every way to give and receive on small spaces, two cells out of balance
    F=[' '.join(['5']+[str(v) for i in range(5) for v in range(5) if v!=i])];worst=0;import random;random.seed(1);G=[cells(F[0])]
    from scipy.spatial import ConvexHull
    for m in(6,7):G.append(cells(b.sphere(m,m)))
    for N in G:
        n=len(N);E=sorted({(min(a,c),max(a,c),0) for a in range(n) for c in N[a]});
        if sum(len(set(x)) for x in N)!=4*n or len(E)>22:continue
        D=[]
        for s in range(n):
            d={s:0};h=[s]
            for x in h:
                for y in N[x]:
                    if y not in d:d[y]=d[x]+1;h.append(y)
            D.append(d)
        H={}
        for m in range(1<<len(E)):
            o=[0]*n
            for i,(a,c,_) in enumerate(E):o[a if m>>i&1 else c]+=1
            if sorted(o)==[1]+[2]*(n-2)+[3]:r=D[o.index(1)][o.index(3)];H[r]=H.get(r,0)+1
        t=f'{n}\n'+'\n'.join(' '.join(map(str,x)) for x in N);o=subprocess.run([f'{OUT}/give','40000000','7'],input=t,capture_output=True,text=True).stdout;z=sum(H.values())
        for x in o.splitlines():
            r,w,p=map(float,x.split());worst=max(worst,abs(p*w-H.get(int(r),0)/z))
        print(n,'cells',len(E),'walls',{r:round(h/z,4) for r,h in H.items()})
    print('largest difference from the exact share of time',round(worst,5));assert worst<.001
def score():
    A=json.load(open(f'{OUT}/runs.json'));R={};X={}
    for f in dict.fromkeys(j[0] for j,*_ in A):
        T={}
        for n in SIZES:
            far=[];sh=[];fs=[]
            for (g,m,i),o,G,N in A:
                if (g,m)!=(f,n):continue
                r,w,p=np.array(o).T;G={int(k):v for k,v in G.items()};mean=(r*w).sum()/w.sum();q=r>=mean;W=(p*w)[q].sum()/w[q].sum();far.append(W/p[r==2][0]);y=dict(zip(r.astype(int),np.log(p)));sh.append((y[3]-y[6])/(y[6]-y[12]) if 12 in y else np.nan);fs.append((G[3]-G[6])/(G[6]-G[12]) if 12 in G else np.nan)
            T[n]=dict(far_against_2_steps=float(np.mean(far)),error=float(np.std(far,ddof=1)/len(far)**.5),fall_3_6_12=float(np.mean(sh)),its_error=float(np.std(sh,ddof=1)/len(sh)**.5),without_mass=float(np.mean(fs)))
        k=T[16600]['far_against_2_steps']/T[2010]['far_against_2_steps'];t=T[16600];R[f]=dict(kept_from_smallest_to_largest=float(k),answer='free' if k>.9 else 'held back' if k<.8 else 'not decided',falls_like_a_field_without_mass=bool(abs(t['fall_3_6_12']/t['without_mass']-1)<=.2 and t['its_error']<=.1*t['without_mass']),sizes=T)
    o,u,s,d=(R[k] for k in('ordinary space','our space, 24 kinds','control: a flat sheet','control: the diamond grid'));ok=s['answer']=='held back' and d['answer']=='free' and d['falls_like_a_field_without_mass'];P=dict(controls=ok,ordinary=o['answer']=='free' and o['falls_like_a_field_without_mass'],ours=u['answer']=='free' and u['falls_like_a_field_without_mass']);R=dict(passes=P,verdict='the controls fail' if not ok else 'works on both' if P['ordinary'] and P['ours'] else 'works on ordinary space only' if P['ordinary'] else 'does not pass',**R);json.dump(R,open(f'{HERE}/give.json','w'),indent=1);print(json.dumps(R,indent=1))
if __name__=='__main__':
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/give',f'{HERE}/give.cpp'],check=True)
    if MODE=='check':check()
    if MODE=='run':
        with Pool(4) as p:json.dump(list(p.imap(go,JOBS,chunksize=1)),open(f'{OUT}/runs.json','w'))
        print('done',flush=True)
    if MODE=='score':score()
