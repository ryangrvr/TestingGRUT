"""Step 2 of the route: five-site cells with one equation at every place, with something on the links. With nothing on them, see bench.py. At the end, the one law there that seems to leave room is taken part of a size further.
python step2.py [scratch]        under a minute on four cores
For each law: can a world begin, with spaces of up to N sites? And how many independent states are left on the small spaces, once everything on the larger ones is taken out? One state left means that nothing can happen.
Exact arithmetic modulo 2^61 - 1"""
import sys,os,subprocess,tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT=sys.argv[1] if len(sys.argv)>1 else tempfile.mkdtemp();P=2**61-1;inv=lambda a:pow(a,-1,P)
for o in('coloured','exact'):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{o}.cpp'],check=True)
A,B,C,D=(int(x)%P for x in(271828182845904523,314159265358979323,141421356237309504,173205080756887729))# weights with no pattern in them
def coloured(N):# links carry 0 or 1, an even number of ones on every triangle
    n={};W=defaultdict(dict);R=defaultdict(list)
    for l in subprocess.run([f'{OUT}/coloured',str(N)],capture_output=True,text=True,check=True).stdout.splitlines():
        y=l.split()
        if y[0]=='n':n[int(y[1])]=int(y[2])
        elif y[0]=='s':W[int(y[1])][int(y[2])]=tuple(map(int,y[3:]))
        else:k=int(y[2]);z=list(map(int,y[4+k:]));R[int(y[1])].append((k,tuple(map(int,y[3:3+k])),list(zip(z[::3],z[1::3],z[2::3]))))
    return n,W,R
def equations(data,place,cost,G,cell,site):# G: how much each kind of writing counts. cell: its weight with 0, 1 or 2 unlike sites. site: weight of a new site
    n,W,R=data;rows=set()
    for i in R:
        if n[i]==5:continue
        def row(L):
            r=defaultdict(int);r[i]+=cost=='one for each wall'
            for g,back in L:
                if cost=='gives the state back':r[i]+=g
                for j,new,u in back:r[j]-=g*cell[u]*(site if new else 1)
            return tuple(sorted((j,v%P) for j,v in r.items() if v%P))
        S=R[i];use=lambda k:G[k-1]
        if place=='writing':q=[row([(1,b)]) for k,_,b in S]
        if place=='wall':q=[row([(use(k)*inv(k),b) for k,read,b in S if w in read]) for w in W[i]]
        if place=='site':q=[row([(use(k)*sum(v in W[i][w] for w in read)*inv(4*k),b) for k,read,b in S if any(v in W[i][w] for w in read)]) for v in range(n[i])]
        rows|={r for r in q if r}
    return rows
def solve(job):
    law,(N,d)=job;kind,*law=law;data=DATA[kind,N];n=data[0];rows=equations(data,*law);use=sorted({j for r in rows for j,_ in r}|{0},key=lambda i:(n[i],i));at={i:k for k,i in enumerate(use)};few=sum(n[i]<=N-d for i in use)
    y=list(map(int,subprocess.run([f'{OUT}/exact',str(few)],input='\n'.join([str(len(rows))]+[f'{k} {at[j]} {v}' for k,r in enumerate(rows) for j,v in r]),capture_output=True,text=True,check=True).stdout.split()));return y[0],y[3],few
half=inv(2);one=(1,1,1);G=(1,A,B,C);BACK,ONE='gives the state back','one for each wall'
LAWS={'known law, at every writing by itself':('links',"writing",BACK,G,one,half),'known law, at every wall':('links','wall',BACK,G,one,half),'known law, at every site':('links','site',BACK,G,one,half),
    'spoiled: a cell with two unlike sites':('links','wall',BACK,G,(1,1,2),half),'spoiled: weight of a site':('links','wall',BACK,G,one,inv(3)),
    'the known law without reconnecting, at every wall':('links','wall',BACK,(1,0,0,C),one,half),
    'like and unlike sites weigh differently, at every wall':('links','wall',BACK,G,(1,A,D),half),'the same, at every site':('links','site',BACK,G,(1,A,D),half),'the same, a wall costs one':('links','wall',ONE,G,(1,A,D),half),'the same, a wall costs one, at every site':('links','site',ONE,G,(1,A,D),half)}
if __name__=='__main__':
    SIZES=((8,2),(9,2));DATA={('links',N):coloured(N) for N,_ in SIZES};J=[(LAWS[n],s) for n in LAWS for s in SIZES]
    with Pool(4) as pool:R=list(pool.map(solve,J))
    for a,n in enumerate(LAWS):print(f'{n:56s}','   '.join(f'{N} sites: {("no ","yes")[r[0]]}, left on spaces of up to {N-d}: {r[1] if r[0] else 0} of {r[2]}' for (N,d),r in zip(SIZES,R[2*a:2*a+2])))
    # shapes only: the control shared by the triangle leaves 12 of 47 states with spaces of up to 10 sites. Now with the equations of some spaces of 10 sites, which reach 11. More equations can only take states away
    code="""
import sys;src=open(sys.argv[2]).read().replace('__file__',repr(sys.argv[2])).split("if __name__=='__main__'")[0];exec(src);EQ={'site':places('site')}
def left(name):
    kind,cost,weight=LAWS[name];w={a:mod(-b) for a,b in weight.items()};R=EQ[kind];use=sorted({0}|{i for i,_,_ in R}|{j for _,_,r in R for (k,s,j) in r if w.get((k,s))},key=lambda i:(V[i],i));at={i:n for n,i in enumerate(use)};few=int(sum(V[i]<=8 for i in use));out=[str(len(R))]
    for n,(i,m,r) in enumerate(R):out.append(f'{n} {at[i]} {mod(cost(m,r,weight))}');out+=[f'{n} {at[j]} {w[k,s]*c%P}' for (k,s,j),c in r.items() if w.get((k,s))]
    y=subprocess.run([f'{OUT}/exact',str(few)],input=chr(10).join(out),capture_output=True,text=True,check=True).stdout.split();return int(y[3]),few
print('shared by the triangle, with',sum(V[i]==10 for i in cells),'spaces of 10 sites added: left on spaces of up to 8 sites: %d of %d'%left('control that must pass, at sites, shared by the triangle'))"""
    for m in(3,2):print(subprocess.run([sys.executable,'-c',code,OUT,f'{HERE}/bench.py'],env={**os.environ,'BENCH_SIZE':f'11,{m}'},capture_output=True,text=True,check=True).stdout.strip())
