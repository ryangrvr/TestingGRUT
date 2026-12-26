"""The exact test of COST.md: what a place may cost.
python cost.py scratch check     the two costs already scored, and nothing else
python cost.py scratch score     the frozen list, once; writes cost.json"""
import sys,os,subprocess,json
from collections import defaultdict
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));P=2**61-1;inv=lambda a:pow(a,-1,P);DATA={}
if __name__=='__main__':OUT,MODE=os.path.abspath(sys.argv[1]),sys.argv[2]
KINDS=('write a site','seal a site','join','cut','copy','clear','start together','end together')
Q=[int(x)%P for x in(271828182845904523,314159265358979323,141421356237309504,173205080756887729,223606797749978969,264575131106459059,331662479035539984,360555127546398929,412310562561766054,435889894354067355,479583152331271954,538516480713450403,556776436283002192,608276253029821968,640312423743284868,655743852430200065)]
EQUAL=[1]*8;PLAIN=[1,Q[2],Q[0],Q[1],Q[3],Q[3],Q[3],Q[3]];ALL=Q[:8]# all alike; without pattern, as in COMBINED.md; and without pattern for all eight kinds
def load(N,keep):# states, their steps by kind, and the counts at each site
    st=[];raw=defaultdict(list);site=defaultdict(list)
    for l in subprocess.run([f'{OUT}/combined',str(N),str(keep),'4'],capture_output=True,text=True,check=True).stdout.splitlines():
        x=l.split()
        if x[0]=='n':st.append(tuple(map(int,x[2:])))
        elif x[0]=='s':site[int(x[1])].append(tuple(map(int,x[3:])))
        else:k=int(x[2]);raw[int(x[1])].append((k%10,int(x[3]),tuple(map(int,x[4:])),(k>=100)+2*(k%100>=20)))# the last: 1 if the link closes an odd number of triangles, 2 if both ends hold from different places
    E={};kind=lambda i,k,j:{1:0,4:1,2:2,3:3}[k] if k<5 else (4 if k==5 else 6)+(st[j][2]<st[i][2])
    for i,q in raw.items():E[i]=[(kind(i,k,j),j,at,z) for k,j,at,z in q]
    return st,E,site
def counts(E,i,v):
    n=[0]*8
    for k,_,at,_ in E[i]:
        if v in at:n[k]+=1
    return n
SHARE=[inv(5),inv(5),inv(5),inv(5),inv(2),inv(2),inv(2),inv(2)]
back=lambda w:lambda s,n:sum(w[k]*SHARE[k]*n[k] for k in range(8))
PURE={'open walls at the place, which are its cells':lambda s,n:s[1],'its links':lambda s,n:s[0],'its neighbours that hold':lambda s,n:s[3],'whether it holds':lambda s,n:s[2],'the places its neighbours had it from':lambda s,n:s[4],'how many had it from here':lambda s,n:s[5],'the steps that touch it':lambda s,n:sum(n),'one for each place':lambda s,n:1,'nothing':lambda s,n:0}
SIGN={'where the link closes an odd number of triangles':1,'where both ends hold from different places':2}
def laws(keep):# the weights of the steps, the cost (None: what the steps weigh, signs included), and which reconnections count with a minus
    L={}
    for name,w in(('equal steps',EQUAL),('steps without pattern',PLAIN)):
        L[f'control: what its steps weigh | {name}']=(w,back(w));L[f'control: its share of the open walls | {name}']=(w,lambda s,n:s[1]*inv(4))
        for c,f in PURE.items():
            if keep or c not in('the places its neighbours had it from','how many had it from here'):L[f'pure: {c} | {name}']=(w,f)
    L['mix: between the two controls']=(PLAIN,lambda s,n:Q[8]*back(PLAIN)(s,n)+(1-Q[8])*s[1]*inv(4))
    L['mix: every count at once']=(PLAIN,lambda s,n:sum(q*x for q,x in zip(Q[1:],list(s)+n+[1])))
    for a in(1,-1):
        for b in(1,-1):
            for c in(1,-1):
                if (a,b,c)!=(1,1,1):r=[a*b,a*b,b,b,c,c,1,1];L[f'from a state: {"-" if a<0 else "+"} for each site, {"-" if b<0 else "+"} for each cell, {"-" if c<0 else "+"} for each that holds']=(EQUAL,back(r))
    x,y,z=Q[9:12];r=[x*y**3,inv(x*y**3),y,inv(y),z,inv(z),z*z,inv(z*z)];L['from a state: any fixed factors for a site, a cell and a holder']=(ALL,back([w*t%P for w,t in zip(ALL,r)]))
    for c,b in SIGN.items():
        if keep or b==1:
            for n,f in(('what its steps weigh',None),('its share of the open walls',lambda s,n:s[1]*inv(4))):L[f'signed: minus {c} | {n}']=(EQUAL,f,b)
    L['signed: minus for every reconnection | its share of the open walls']=(EQUAL,lambda s,n:s[1]*inv(4),4)# with what its steps weigh, this is one of the laws from a state
    L['one equation for the plain sum: the place as it is, and after each step that touches it']=([5,5,5,5,2,2,2,2],lambda s,n:-1)
    return L
def exact(R,few,more=()):return subprocess.run([f'{OUT}/exact',str(few),*more],input='\n'.join([str(len(R))]+[f'{k} {j} {v}' for k,q in enumerate(R) for j,v in q]),capture_output=True,text=True,check=True).stdout.splitlines()
def solve(job):
    N,keep,name=job;st,E,site=DATA[N,keep];w,f,minus=(*laws(keep)[name],0)[:3];ids=sorted(range(len(st)),key=lambda i:(st[i][0],i));at={i:k for k,i in enumerate(ids)};R=set()
    for i in E:
        if i==0:continue# the blank smallest space is where a world begins
        for v in range(st[i][0]):
            q=defaultdict(int)
            if f:q[at[i]]+=f(site[i][v],counts(E,i,v))
            for k,j,t,z in E[i]:
                if v in t:
                    x=w[k]*SHARE[k]*(-1 if z&minus or(minus==4 and k in(2,3)) else 1);q[at[j]]-=x
                    if not f:q[at[i]]+=x
            q=tuple(sorted((j,x%P) for j,x in q.items() if x%P))
            if q:R.add(q)
    few=sum(s[0]<=N-2 for s in st);less=sum(s[0]<=N-3 for s in st);y=exact(R,few,('1',));ok,_,_,n=map(int,y[-1].split());out=dict(begins=bool(ok),left=n if ok else 0,of=few)
    if ok:
        S=[list(zip(map(int,l.split()[1::2]),map(int,l.split()[2::2]))) for l in y[:-1]]
        if less:out.update(left_further_in=int(exact(S,less)[-1].split()[3]) if S else less,of_further_in=less)
        full=lambda k:2*(st[ids[k]][0]+st[ids[k]][1])==st[ids[k]][0]*(st[ids[k]][0]-1);O=[k for k in range(few) if not full(k)];to={k:j+1 for j,k in enumerate(O+[k for k in range(few) if full(k)])}# every two sites linked
        if O:out.update(left_where_a_link_is_missing=int(exact([[(to[j],v) for j,v in q] for q in S],len(O)+1)[-1].split()[3])-1 if S else len(O))
    return out
def nearby(job):# which small changes of the first control, read from how many steps of each kind touch the place, still let a blank world begin?
    N,keep=job;st,E,site=DATA[N,keep];types={};low=set();first=set();rows=[]
    for i in sorted(E,key=lambda i:st[i][0]):
        for v in range(st[i][0]):
            if i==0:continue
            t=tuple(counts(E,i,v))
            if t not in types:types[t]=len(types)+1
            if st[i][0]<=N-2:low.add(types[t])
            if st[i][0]<=N-3:first.add(types[t])
            q=defaultdict(int);q['t',types[t]]-=1
            for k,j,a,_ in E[i]:
                if v in a:x=ALL[k]*SHARE[k];q['s',j]+=x;q['s',i]-=x
            rows.append(tuple(q.items()))
    order=sorted(first)+sorted(low-first)+[t for t in types.values() if t not in low];at={('t',t):k+1 for k,t in enumerate(order)};R=[[(at[c] if c[0]=='t' else len(order)+1+c[1],x%P) for c,x in q if x%P] for q in rows]
    y=exact(R,len(low)+1,('1',));S=[list(zip(map(int,l.split()[1::2]),map(int,l.split()[2::2]))) for l in y[:-1]]
    return dict(kinds_of_place=len(low),changes_that_still_begin=int(y[-1].split()[3])-1,kinds_further_in=len(first),changes_further_in=int(exact(S,len(first)+1)[-1].split()[3])-1 if first and S else None)
SIZES={1:(7,8),0:(8,9)}
def verdict(a,b):
    if not a['begins'] or not b['begins']:return 'closed: a blank world cannot begin'
    if b['left']<=1:return 'closed: one state'
    return 'candidate' if a['left']>1 and b['left_further_in']>=a['left'] and b['left_where_a_link_is_missing']>1 else 'not settled: to be followed outward'
if __name__=='__main__':
    for o,d in(('combined','.'),('exact','../on_paper/bench')):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{d}/{o}.cpp'],check=True)
    small=[(SIZES[k][0],k) for k in(1,0)];large=[(SIZES[k][1],k) for k in(1,0)]
    for s in small:DATA[s]=load(*s)
    for N,k in small:# a cost made from a state must have that state as a solution. This says nothing about how many others there are
        st,E,site=DATA[N,k]
        for a in(1,-1):
            for b in(1,-1):
                for c in(1,-1):
                    psi=lambda i:a**st[i][0]*b**st[i][1]*c**st[i][2];r=back([a*b,a*b,b,b,c,c,1,1])
                    assert all((r(None,counts(E,i,v))*psi(i)-sum(SHARE[m]*psi(j) for m,j,t,_ in E[i] if v in t))%P==0 for i in list(E)[:300] for v in range(st[i][0]))
    if MODE=='check':
        with Pool(4) as p:
            J=[(*s,n) for s in small for n in laws(s[1]) if n.startswith('control')]
            for j,o in zip(J,p.map(solve,J)):print(j,o)
        print({k:len(laws(k)) for k in(1,0)},'costs in the list')
    if MODE=='score':
        with Pool(4) as p:J=[(*s,n) for s in small for n in laws(s[1])];A=dict(zip(J,p.map(solve,J,chunksize=1)))
        DATA.update(zip(large,map(lambda s:load(*s),large)))
        J=[(N,k,n) for N,k in large for n in laws(k) if A[SIZES[k][0],k,n]['begins']]# what cannot begin with fewer equations cannot begin with more
        with Pool(3) as p:
            near=p.map_async(nearby,[(7,1),(8,0),(9,0),(8,1)],chunksize=1);B=dict(zip(J,p.map(solve,J,chunksize=1)));near=dict(zip(['source kept, 7 sites','holding only, 8 sites','holding only, 9 sites','source kept, 8 sites'],near.get()))
        T={('source kept' if k else 'holding only'):{n:dict(verdict=verdict(A[SIZES[k][0],k,n],B.get((SIZES[k][1],k,n),dict(begins=False))),smaller=A[SIZES[k][0],k,n],larger=B.get((SIZES[k][1],k,n))) for n in laws(k)} for k in(1,0)}
        json.dump(dict(costs=T,near_the_first_control=near),open(f'{HERE}/cost.json','w'),indent=1)
        for k,t in T.items():
            print(k)
            for n,o in t.items():print('  ',o['verdict'],'|',n)
        print(near)
