"""Read after the score of COST.md: costs made from a state with one factor for each site, by its links, whether it holds and how many had it from it.
Every factor and every weight of a step is without pattern, so the answer holds for almost all choices. python cost_after.py scratch      about a minute"""
import sys,os,subprocess,json
from collections import defaultdict
from multiprocessing import Pool
OUT=os.path.abspath(sys.argv[1]);sys.argv=['cost.py',OUT,'none'];import cost as c;c.OUT=OUT;P=c.P
def job(x):
    N,keep=x;st=[];raw=defaultdict(list)
    for l in subprocess.run([f'{OUT}/combined',str(N),str(keep),'5'],capture_output=True,text=True,check=True).stdout.splitlines():
        y=l.split()
        if y[0]=='n':st.append(tuple(map(int,y[2:])))
        elif y[0]=='e':raw[int(y[1])].append((int(y[2])%10,int(y[3]),tuple(map(int,y[4:]))))
    ids=sorted(range(len(st)),key=lambda i:(st[i][0],i));at={i:k for k,i in enumerate(ids)};R=set()
    for i,E in raw.items():
        if i==0:continue
        me=c.inv(st[i][5]);S=[]
        for k,j,t in E:
            m={1:0,4:1,2:2,3:3}[k] if k<5 else (4 if k==5 else 6)+(st[j][2]<st[i][2]);S.append((c.ALL[m]*c.SHARE[m]%P*st[j][5]%P*me%P,j,t))
        for v in range(st[i][0]):# after dividing by that state (statement A)
            q=defaultdict(int)
            for w,j,t in S:
                if v in t:q[at[i]]+=w;q[at[j]]-=w
            q=tuple(sorted((j,z%P) for j,z in q.items() if z%P))
            if q:R.add(q)
    few=sum(s[0]<=N-2 for s in st);ok,_,_,n=map(int,c.exact(R,few)[-1].split());return f'{"source kept" if keep else "holding only"}, {N} sites',dict(begins=bool(ok),left=n,of=few)
if __name__=='__main__':
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/combined',f'{c.HERE}/combined.cpp'],check=True)
    with Pool(3) as p:T=dict(p.imap_unordered(job,[(8,1),(9,0),(8,0),(7,1)]))
    print(T);json.dump(T,open(f'{c.HERE}/cost_after.json','w'),indent=1)
