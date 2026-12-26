"""The two open cases of RECONNECT.md, with exact equations beyond the largest size, for the states near the few that are not pinned down.
Any set of true equations gives a ceiling, so leaving most of them out is safe. python reconnect_edge.py scratch steps      about two minutes"""
import sys,os,json,subprocess
from collections import defaultdict
from multiprocessing import Pool
OUT,FAR=os.path.abspath(sys.argv[1]),int(sys.argv[2]);sys.argv=['reconnect.py',OUT,'none'];import reconnect as r,reconnect_after as a
def load(N,keep,extra=None):
    st=[];E=defaultdict(list)
    for l in subprocess.run([f'{OUT}/combined',str(N),str(keep),'1' if extra is None else '3'],input=None if extra is None else ' '.join(map(str,extra)),capture_output=True,text=True,check=True).stdout.splitlines():
        x=l.split()
        if x[0]=='n':st.append(tuple(map(int,x[2:])))
        else:E[int(x[1])].append((int(x[2]),int(x[3]),tuple(map(int,x[4:]))))
    return st,E
def left(D,N,g):# states left on spaces of up to N-2 sites, and which of those are not all the same
    st,E=D;ids=sorted(range(len(st)),key=lambda i:(st[i][0],i));at={i:k for k,i in enumerate(ids)};few=sum(s[0]<=N-2 for s in st);y=a.exact([[(at[j],v) for j,v in q] for q in a.rows(D,99,g,False)],few,('1',));piv={}
    for l in y[:-1]:
        x=l.split()[1:];q=dict(zip(map(int,x[::2]),map(int,x[1::2])))
        while q:
            j=max(q)
            if j not in piv:c=r.inv(q[j]);piv[j]={k:v*c%r.P for k,v in q.items()};break
            c=q[j]
            for k,v in piv[j].items():
                q[k]=(q.get(k,0)-c*v)%r.P
                if not q[k]:del q[k]
    val=[]# each small state as a combination of the free ones
    for j in range(few):
        c=defaultdict(int)
        if j in piv:
            for k,v in piv[j].items():
                if k!=j:
                    for f,w in val[k].items():c[f]=(c[f]-v*w)%r.P
        else:c[j]=1
        val.append({f:w for f,w in c.items() if w})
    return int(y[-1].split()[3]),few,[ids[j] for j in range(few) if val[j]!=val[0]]
def job(x):
    name,N,keep,g=x;st,E=D=load(N,keep);n,few,odd=left(D,N,g);near=defaultdict(set)
    for i in E:
        for k,j,_ in E[i]:
            if g[k]:near[i].add(j);near[j].add(i)
    seen=set(odd);edge=set(odd)
    for _ in range(FAR):edge={j for i in edge for j in near[i]}-seen;seen|=edge
    extra=sorted(i for i in seen if st[i][0]==N);D2=load(N,keep,extra);assert D2[0][:len(st)]==st;m,few2,odd2=left(D2,N,g);return f'{name} | {"source kept" if keep else "holding only"}',dict(largest=N,before=n,of=few,not_pinned=len(odd),equations_added_at_states=len(extra),steps_away=FAR,after=m,of_after=few2,not_pinned_after=[D2[0][i][:3] for i in odd2])
if __name__=='__main__':
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/combined',f'{r.HERE}/combined.cpp'],check=True);subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/exact',f'{r.HERE}/../on_paper/bench/exact.cpp'],check=True)
    T={}
    with Pool(2) as p:
        for k,o in p.imap_unordered(job,[('different places',8,1,a.A),('both hold',9,0,a.B)]):T[k]=o;print(k,json.dumps(o),flush=True)
    json.dump(T,open(f'{r.HERE}/reconnect_edge.json','w'),indent=1)
