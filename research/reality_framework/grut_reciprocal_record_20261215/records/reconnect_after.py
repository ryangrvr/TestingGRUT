"""Read after the score of RECONNECT.md. Are the extra states real, or do they come from stopping at a largest size?
python reconnect_after.py scratch      writes reconnect_after.json, about two minutes"""
import sys,os,json,subprocess
from collections import defaultdict,Counter
from multiprocessing import Pool
OUT=os.path.abspath(sys.argv[1]);sys.argv=['reconnect.py',OUT,'none'];import reconnect as r
P,inv=r.P,r.inv;EQUAL=lambda g:{k:1 if w else 0 for k,w in g.items()};A,B=r.NEW['both hold, from different places'][0],r.NEW['both hold'][0];C=r.OLD['combined rule'][0]
def load(N,keep):
    st=[];E=defaultdict(list)
    for l in subprocess.run([f'{OUT}/combined',str(N),str(keep),'2'],capture_output=True,text=True,check=True).stdout.splitlines():
        x=l.split()
        if x[0]=='n':st.append(tuple(map(int,x[2:])))
        else:E[int(x[1])].append((int(x[2]),int(x[3]),tuple(map(int,x[4:]))))
    return st,E
def rows(D,N,g,finite):# finite: the state is zero on the largest spaces, and their equations are asked too. Then it holds at every size
    st,E=D;R=set()
    for i in E:
        if i==0 or (st[i][0]==N and not finite):continue
        S=[(g[k],j,at) for k,j,at in E[i] if g[k]]
        for v in range(st[i][0]):
            q=defaultdict(int)
            for w,j,at in S:
                if v in at:w=w*inv(len(at))%P;q[i]+=w;q[j]-=w
            q=tuple(sorted((j,x%P) for j,x in q.items() if x%P and not(finite and st[j][0]==N)))
            if q:R.add(q)
    return R
def exact(R,few,more=()):
    y=subprocess.run([f'{OUT}/exact',str(few),*more],input='\n'.join([str(len(R))]+[f'{k} {j} {v}' for k,q in enumerate(R) for j,v in q]),capture_output=True,text=True,check=True).stdout.splitlines();return y
def job(a):
    name,N,keep,g=a;D=st,E=load(N,keep);ids=sorted(range(len(st)),key=lambda i:(st[i][0],i));at={i:k for k,i in enumerate(ids)};move=lambda R,d=0:[[(at[j]+d,v) for j,v in q] for q in R];R=move(rows(D,N,g,False));out={}
    for m in range(5,N-1):few=sum(s[0]<=m for s in st);out[f'left on spaces of up to {m} sites']=[int(exact(R,few)[-1].split()[3]),few]
    F=move(rows(D,N,g,True),1);n=sum(s[0]<N for s in st);out['real at every size, and only on spaces of up to %d sites'%(N-1)]=int(exact(F,n+1)[-1].split()[3])-1
    few=sum(s[0]<=N-2 for s in st);Z=[dict(zip(map(int,x[1::2]),map(int,x[2::2]))) for x in (l.split() for l in exact(R,few,('1',))) if x[0]=='r'];piv={}# solve what is left, and see where the extra states sit
    for q in Z:
        while q:
            j=max(q)
            if j not in piv:c=inv(q[j]);piv[j]={k:v*c%P for k,v in q.items()};break
            c=q[j];p=piv[j]
            for k,v in p.items():
                q[k]=(q.get(k,0)-c*v)%P
                if not q[k]:del q[k]
    free=[j for j in range(few) if j not in piv];V=[]
    for f in free:
        x=[0]*few;x[f]=1
        for j in range(few):
            if j in piv:x[j]=-sum(v*x[k] for k,v in piv[j].items() if k!=j)%P
        V.append(x)
    differ=[j for j in range(few) if any((x[j]-x[0])%P for x in V)];out['states where they are not all the same']=Counter(f'{st[ids[j]][0]} sites, {st[ids[j]][1]} cells, {st[ids[j]][2]} holding' for j in differ);return f'{name} | {"source kept" if keep else "holding only"} | {N} sites',out
J=[('different places',8,1,A),('different places, equal weights',8,1,EQUAL(A)),('combined rule, equal weights',8,1,EQUAL(C)),('both hold, equal weights',8,1,EQUAL(B)),('both hold',9,0,B),('both hold, equal weights',9,0,EQUAL(B)),('combined rule, equal weights',9,0,EQUAL(C)),('both hold',8,0,B),('both hold, equal weights',8,0,EQUAL(B)),('combined rule, equal weights',8,0,EQUAL(C)),('different places',7,1,A),('different places, equal weights',7,1,EQUAL(A)),('combined rule, equal weights',7,1,EQUAL(C))]
if __name__=='__main__':
    for o,d in(('combined','.'),('exact','../on_paper/bench')):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{r.HERE}/{d}/{o}.cpp'],check=True)
    T={}
    with Pool(4) as p:
        for k,o in p.imap(job,J,chunksize=1):T[k]=o;print(k,json.dumps(o),flush=True)
    json.dump(T,open(f'{r.HERE}/reconnect_after.json','w'),indent=1)
