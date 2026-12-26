"""The equations of challenge.py with size irrelevant, solved faster: spaces of one kind are put together first. It agrees with challenge.py at 7 sites.
python challenge_fast.py scratch 7 8      scratch holds loose and dense (dense.cpp, compiled with -O3 -march=native -fopenmp -ffp-contract=off)"""
import sys,os,subprocess;from collections import defaultdict,Counter
O=os.path.abspath(sys.argv.pop(1));P=2147483629;Q=(271828183,314159265,141421356);W={'all above zero':(1,1,1),'size below zero, reconnecting and ties above':(-1,1,1),'size below zero, without pattern':(-Q[0],Q[1],Q[2])}
def load(N):
    st={};E=defaultdict(list)
    for l in subprocess.run([O+'/loose',str(N)],capture_output=True,text=True).stdout.splitlines():
        x=l.split()
        if x[0]=='n':st[int(x[1])]=int(x[2])
        else:E[int(x[1])].append((int(x[2]),int(x[3])))
    return st,E
for N in map(int,sys.argv[1:]):
    st,E=load(N);up=list(range(len(st)))
    def find(x):
        while up[x]!=x:up[x]=up[up[x]];x=up[x]
        return x
    for i in E:
        for k,j in E[i]:
            if k in(1,4):
                a,b=find(i),find(j)
                if a!=b:up[max(a,b,key=lambda z:(st[z],z))]=min(a,b,key=lambda z:(st[z],z))
    R={n:set() for n in W}
    for i in E:
        if i==0:continue
        q=Counter((k,find(j)) for k,j in E[i])
        for n,w in W.items():
            g=dict(zip((1,4,2,3,5,6),(w[0],w[0],w[1],w[1],w[2],w[2])));r=defaultdict(int);a=find(i)
            for (k,j),m in q.items():
                if j!=a:r[a]+=m*g[k];r[j]-=m*g[k]
            r=tuple(sorted((j,v%P) for j,v in r.items() if v%P))
            if r:R[n].add(r)
    small={find(i) for i in st if st[i]<=N-2};print(N,'sites, kinds of space once size matters nowhere:',len({find(i) for i in E}),'of',len(E),'| those met on at most',N-2,'sites:',len(small),flush=True)
    for n in W:
        cols={j for r in R[n] for j,_ in r};order=sorted(cols,key=lambda j:(j in small,-st[j],j));at={j:k for k,j in enumerate(order)};few=len(small&cols)
        # columns that stand in one row only, and are not small, take that row out: they can always be met
        rows=[dict(r) for r in R[n]];inrow=defaultdict(set)
        for a,r in enumerate(rows):
            for j in r:inrow[j].add(a)
        todo=[j for j in cols if len(inrow[j])==1 and j not in small];dead=set()
        while todo:
            j=todo.pop()
            if len(inrow[j])!=1:continue
            a=next(iter(inrow[j]))
            for z in rows[a]:
                inrow[z].discard(a)
                if len(inrow[z])==1 and z not in small:todo.append(z)
            dead.add(a)
        L=[r for a,r in enumerate(rows) if a not in dead];C=sorted({j for r in L for j in r},key=lambda j:(j in small,-st[j],j));at={j:k for k,j in enumerate(C)};f2=len(small&set(C))
        o=subprocess.run([O+'/dense'],input=f'{len(L)} {len(C)} {f2}\n'+'\n'.join(f'{a} {at[j]} {v}' for a,r in enumerate(L) for j,v in r.items()),capture_output=True,text=True).stdout.split()
        print('  size nowhere + one equation |',n,'| left',int(o[1])+len(small)-f2 if L else len(small),'of',len(small),'| core',len(L),'x',len(C),flush=True)
