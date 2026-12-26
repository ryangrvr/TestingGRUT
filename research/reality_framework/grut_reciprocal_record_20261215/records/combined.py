"""The combined rule of COMBINED.md on small spaces, exactly. Two or three minutes.
python combined.py [scratch]"""
import sys,os,subprocess,tempfile
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor as Pool
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));OUT=sys.argv[1] if len(sys.argv)>1 else tempfile.mkdtemp();P=2**61-1;inv=lambda a:pow(a,-1,P)
for o,d in(('combined','.'),('exact','../on_paper/bench')):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{d}/{o}.cpp'],check=True)
def load(N,keep):
    st={};E=defaultdict(list)
    for l in subprocess.run([f'{OUT}/combined',str(N),str(keep)],capture_output=True,text=True,check=True).stdout.splitlines():
        x=l.split()
        if x[0]=='n':st[int(x[1])]=tuple(map(int,x[2:]))# sites, cells, holding, symmetries
        else:E[int(x[1])].append((int(x[2]),int(x[3]),tuple(map(int,x[4:]))))
    return st,E
Q=[int(x)%P for x in(271828182845904523,314159265358979323,141421356237309504,173205080756887729)]# weights with no pattern in them
# how much each kind of step counts: the four writings of space, copying and clearing, and two that start or end together. The last two are one law, and count the same
ONE={1:1,2:Q[0],3:Q[1],4:Q[2],5:Q[3],6:Q[3]};NOPAIR={**ONE,6:0};STILL={**ONE,2:0,3:0}
def equations(D,place,cost,g):
    st,E=D;rows=set()
    for i in E:
        if i==0:continue# the blank smallest space is where a world begins
        def row(L,c):
            r=defaultdict(int);r[i]+=c
            for w,j in L:
                if cost=='back':r[i]+=w
                r[j]-=w
            return tuple(sorted((j,v%P) for j,v in r.items() if v%P))
        S=[(g[k],j,at) for k,j,at in E[i] if g[k]]
        if place=='step':q=[row([(1,j)],0) for _,j,_ in S]
        if place=='whole':q=[row([(w,j) for w,j,_ in S],st[i][1] if cost=='walls' else 0)]
        if place=='site':
            q=[];n=st[i][0];crowd=Counter()
            for k,j,at in E[i]:
                if k==1:crowd.update(at)
            for v in range(n):q.append(row([(w*inv(len(at)),j) for w,j,at in S if v in at],crowd[v]*inv(4) if cost=='walls' else 0))
        rows|={r for r in q if r}
    return rows
def solve(job):
    N,keep,place,cost,g=job;st,_=D=DATA[N,keep];rows=equations(D,place,cost,g);use=sorted({0}|{j for r in rows for j,_ in r},key=lambda i:(st[i][0],i));at={i:k for k,i in enumerate(use)};few=sum(st[i][0]<=N-2 for i in use)
    y=list(map(int,subprocess.run([f'{OUT}/exact',str(few)],input='\n'.join([str(len(rows))]+[f'{k} {at[j]} {v}' for k,r in enumerate(rows) for j,v in r]),capture_output=True,text=True,check=True).stdout.split()));return y[0],y[3] if y[0] else 0,few,len(rows)
if __name__=='__main__':
    SIZES=[(8,0),(9,0),(6,1),(7,1)];DATA={s:load(*s) for s in SIZES}
    for (N,keep),(st,E) in DATA.items():
        F=defaultdict(int)
        for i in E:
            for k,j,_ in E[i]:F[i,j]+=1
        assert all(j not in E or F[i,j]*st[j][3]==F[j,i]*st[i][3] for i,j in F);assert all(st[i][2]!=1 or all(st[j][2]>0 for _,j,_ in E[i]) for i in E)
        print(f'up to {N} sites,','source kept:' if keep else 'holding only:',Counter(v[0] for v in st.values()),'every step can be undone, and a single copy is never lost')
    LAWS={'every step gives the state back, at every step by itself':('step','back',ONE),'the same, one equation at every site':('site','back',ONE),'the same without the start together':('site','back',NOPAIR),'the same without reconnecting space':('site','back',STILL),'open walls cost, one equation at every site':('site','walls',ONE),'open walls cost, one equation for the whole':('whole','walls',ONE)}
    J=[(N,k,*LAWS[n]) for k in(0,1) for n in LAWS for N,kk in SIZES if kk==k]
    with Pool(4) as p:R=dict(zip([(N,k,n) for k in(0,1) for n in LAWS for N,kk in SIZES if kk==k],p.map(solve,J)))
    for k in(0,1):
        print('source kept' if k else 'holding only')
        for n in LAWS:print(f'  {n:58s}','   '.join(f'{N} sites: {("cannot begin","begins")[R[N,k,n][0]]}, left {R[N,k,n][1]} of {R[N,k,n][2]}' for N,kk in SIZES if kk==k))
