"""The survivors of reconnect_edge.py, followed outward in size with only the equations around them.
All other states of up to 7 sites (6 with the source kept) are already pinned to one value by the full listing, and that is used.
python reconnect_local.py scratch      each plan is a list of regions: at most so many new sites, and at most so many other steps, away from the survivors"""
import sys,os,json,subprocess
from collections import defaultdict,Counter
from multiprocessing import Pool
OUT=os.path.abspath(sys.argv[1]);sys.argv=['reconnect.py',OUT,'none'];import reconnect as r,reconnect_after as a
def job(x):
    name,N0,keep,g,odd_is,small,full,plan=x;extra=[];T=[]# full: a space on which the survivors sit, as sites and cells
    def listing():
        st=[];E=defaultdict(list)
        for l in subprocess.run([f'{OUT}/combined',str(N0),str(keep),'3'],input=' '.join(map(str,extra)),capture_output=True,text=True,check=True).stdout.splitlines():
            y=l.split()
            if y[0]=='n':st.append(tuple(map(int,y[2:])))
            else:E[int(y[1])].append((int(y[2]),int(y[3]),tuple(map(int,y[4:]))))
        return st,E
    while True:# first all states on spaces as large as the survivors', so that they are in the list
        st,E=listing();new=[i for i in range(len(st)) if st[i][0]==small and i not in E]
        if not new:break
        extra+=new
    odd=[i for i in range(len(st)) if st[i][:2]==full and st[i][2] in odd_is];pinned={i for i in range(len(st)) if st[i][0]<=small}-set(odd);best={i:{(0,0)} for i in odd};asked=set();kept=set();assert sum(x[0]<=small for x in st)==(460 if keep else 197),'not the states of the full listing'
    for up,side in plan:
        while True:# all states within the region, each with its list of steps
            todo=[(i,p) for i in list(best) for p in best[i] if i in E];grown=False
            while todo:
                i,(u,w)=todo.pop()
                for k,j,_ in E.get(i,()):
                    if not g[k]:continue
                    p=(u+1,w) if k==1 else (u,w+1)
                    if p[0]>up or p[1]>side or any(q[0]<=p[0] and q[1]<=p[1] for q in best.get(j,())):continue
                    best[j]={q for q in best.get(j,()) if not(p[0]<=q[0] and p[1]<=q[1])}|{p};grown=True;todo.append((j,p))
            new=sorted(i for i in best if i not in E)
            if not new:break
            extra+=new;st,E=listing()
        E2={i:E[i] for i in best if i!=0 and i not in asked};asked|=set(E2);kept|=a.rows((st,E2),99,g,False);R=set()
        for q in kept:
            q=tuple((j,v) for j,v in q if j not in pinned)# less the common value: pinned states are zero
            if q:R.add(q)
        use=sorted({j for q in R for j,_ in q}|set(odd),key=lambda j:(j not in odd,j));at={j:k+1 for k,j in enumerate(use)};y=a.exact([[(at[j],v) for j,v in q] for q in R],len(odd)+1,('1',));n=int(y[-1].split()[3])-1;piv={}# and which of them are still free
        for l in y[:-1]:
            z=l.split()[1:];q=dict(zip(map(int,z[::2]),map(int,z[1::2])))
            while q:
                j=max(q)
                if j not in piv:c=r.inv(q[j]);piv[j]={k:v*c%r.P for k,v in q.items()};break
                c=q[j]
                for k,v in piv[j].items():
                    q[k]=(q.get(k,0)-c*v)%r.P
                    if not q[k]:del q[k]
        val={}
        for j in range(1,len(odd)+1):
            c=defaultdict(int)
            if j in piv:
                for k,v in piv[j].items():
                    if k!=j:
                        for f,w in val[k].items():c[f]=(c[f]-v*w)%r.P
            else:c[j]=1
            val[j]={f:w for f,w in c.items() if w}
        gone=[i for i in odd if not val[at[i]]];odd=[i for i in odd if val[at[i]]];pinned|=set(gone);best={i:{(0,0)} for i in odd}
        T.append(dict(new_sites=up,other_steps=side,equations_at=len(asked),largest_space=max(st[i][0] for i in asked),states_left_besides_the_common_one=n,on=[st[i][:3] for i in odd][:3],steps_there=[dict(Counter(k for k,_,_ in E[i])) for i in odd][:3]));print(name,T[-1],flush=True)
        json.dump(T,open(f'{OUT}/{name}.json','w'))
        if not n:break
    return name,T
if __name__=='__main__':
    for o,d in(('combined','.'),('exact','../on_paper/bench')):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{r.HERE}/{d}/{o}.cpp'],check=True)
    W,H=[(2,0),(2,1),(3,1),(4,0),(2,2),(3,2)],[(2,0),(2,1),(3,0)]
    J=[('different places',6,1,a.A,(6,),6,(6,9),W),('both hold, holding only',7,0,a.B,(0,1),7,(7,14),H)]
    with Pool(2) as p:T=dict(p.imap_unordered(job,J))
    json.dump(T,open(f'{r.HERE}/reconnect_local.json','w'),indent=1)
