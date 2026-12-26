"""The exact test of CHALLENGE.md, section 1. A few minutes.
python challenge.py scratch     once; writes challenge.json"""
import sys,os,json,subprocess
from collections import defaultdict,Counter
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT=os.path.abspath(sys.argv[1]);sys.argv=['minus.py',OUT,'none'];sys.path.insert(0,HERE);import minus as m
c=m.c;P=m.P;Q=m.Q
W={'all above zero':(1,1,1),'size below zero, reconnecting and ties above':(-1,1,1),'size below zero, without pattern':(-Q[0],Q[1],Q[2])}
def rows(N,local,whole,site=None):
    st,E=c.DATA[N,1];R=set();tidy=lambda r:tuple(sorted((j,v%P) for j,v in r.items() if v%P))
    if site:g=dict(zip((1,4,2,3,5,6),(site[0],site[0],site[1],site[1],site[2],site[2])));return c.equations((st,E),'site','back',g)
    for i in E:
        if local:
            for k,j,_ in E[i]:
                if k in(1,4):R.add(tidy({i:1,j:-1}) if i<j else tidy({j:1,i:-1}))
        if whole and i:
            g=dict(zip((1,4,2,3,5,6),(whole[0],whole[0],whole[1],whole[1],whole[2],whole[2])));r=defaultdict(int)
            for k,j,_ in E[i]:r[i]+=g[k];r[j]-=g[k]
            r=tidy(r)
            if r:R.add(r)
    return R
def solve(job):
    N,name,local,whole,site=job;st,E=c.DATA[N,1];R=rows(N,local,whole,site);use=sorted({0}|{j for r in R for j,_ in r},key=lambda i:(st[i][0],i));at={i:k for k,i in enumerate(use)};few=sum(st[i][0]<=N-2 for i in use)
    y=list(map(int,subprocess.run([f'{OUT}/exact',str(few)],input='\n'.join([str(len(R))]+[f'{k} {at[j]} {v}' for k,r in enumerate(R) for j,v in r]),capture_output=True,text=True,check=True).stdout.split()));return N,name,dict(begins=bool(y[0]),left=y[3] if y[0] else 0,of=few,unknowns=len(use),equations=len(R))
def kept(N):# if size does not matter at any place now, does it still not matter after one step of the rest of the law?
    st,E=c.DATA[N,1];up=list(range(max(st)+1))
    def find(x):
        while up[x]!=x:up[x]=up[up[x]];x=up[x]
        return x
    for i in E:
        for k,j,_ in E[i]:
            if k in(1,4):up[find(i)]=find(j)
    def after(i,ks):
        q=Counter()
        for k,j,_ in E[i]:
            if k in ks and find(j)!=find(i):q[find(j)]+=1
        return q
    o={}
    for n,ks in(('reconnecting',(2,3)),('ties',(5,6)),('both',(2,3,5,6))):
        a=b=0
        for i in E:
            for k,j,_ in E[i]:
                if k==1 and j in E:a+=1;b+=after(i,ks)!=after(j,ks)
        o[n]=[b,a]
    return dict(broken_of_all_pairs=o,classes=len({find(i) for i in E}),classes_by_sites={n:len({find(i) for i in E if st[i][0]<=n}) for n in range(5,N)})
if __name__=='__main__':
    for o,d in(('loose','../records'),('exact','bench')):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{d}/{o}.cpp'],check=True)
    m.load(7);m.load(8);J=[]
    for N in(7,8):
        for n,w in W.items():J+=[(N,f'one equation for the whole | {n}',False,w,None),(N,f'size matters nowhere, and one equation for the whole | {n}',True,w,None)]
        J+=[(N,'size matters nowhere, and nothing else',True,None,None),(N,'an equation at every place | size below zero, reconnecting and ties above',False,None,W['size below zero, reconnecting and ties above'])]
    with Pool(4) as p:R=dict(((f'{N} sites | {n}'),o) for N,n,o in p.imap(solve,J,chunksize=1))
    R=dict(counts=R,is_it_kept={N:kept(N) for N in(7,8)});json.dump(R,open(f'{HERE}/challenge.json','w'),indent=1)
    for k,v in R['counts'].items():print(k,v)
    print(json.dumps(R['is_it_kept']))
