"""The checks of ONE_STATE.md.
python one_state.py scratch paper     known answers only: the state of light, one tree of sources, and the grid program against exact counts
python one_state.py scratch score     the frozen list, once; writes one_state.json"""
import sys,os,subprocess,json
from collections import defaultdict
from multiprocessing import Pool
import numpy as np
OUT,MODE=os.path.abspath(sys.argv[1]),sys.argv[2];sys.argv=['cost.py',OUT,'none'];import cost as c;c.OUT=OUT;P=c.P;DATA={}
JOINT=('the two hold from each other','one had it from the other','both hold','both hold from the same place')
def load(N,keep):
    st=[];raw=defaultdict(list);site=defaultdict(list)
    for l in subprocess.run([f'{OUT}/combined',str(N),str(keep),'6'],capture_output=True,text=True,check=True).stdout.splitlines():
        x=l.split()
        if x[0]=='n':st.append(tuple(map(int,x[2:])))# ... and from 5 on the four counts of pairs
        elif x[0]=='s':site[int(x[1])].append(tuple(map(int,x[3:])))# ... and from 6 on
        else:raw[int(x[1])].append((int(x[2])%10,int(x[3]),tuple(map(int,x[4:]))))
    return st,{i:[({1:0,4:1,2:2,3:3}[k] if k<5 else (4 if k==5 else 6)+(st[j][2]<st[i][2]),j,t) for k,j,t in q] for i,q in raw.items()},site
def bases():
    B={}
    for a in(1,-1):
        for b in(1,-1):
            for h in(1,-1):B[f'{"+-"[a<0]}site {"+-"[b<0]}cell {"+-"[h<0]}holder']=(c.EQUAL,[a*b,a*b,b,b,h,h,1,1])
    x,y,z=c.Q[9:12];i=c.inv;B['any fixed factors']=(c.ALL,[x*y**3%P,i(x*y**3),y,i(y),z,i(z),z*z%P,i(z*z)]);return B
WAYS={'added once':(1,None),'taken off once':(-1,None),'added, any number':(c.Q[12],None),'times any number':(0,c.Q[13])}
def solve(job):# in the state: a factor for each such pair, and the cost made from it. In the cost: the count of such pairs at the place changes the cost
    N,keep,J,how,base=job;st,E,site=DATA[N,keep];w,r=bases()[base];ids=sorted(range(len(st)),key=lambda i:(st[i][0],i));at={i:k for k,i in enumerate(ids)};R=set();state=how.startswith('in the state');f=-1 if 'minus' in how else c.Q[14];pw={d:pow(f,d%(P-1),P) for d in range(-40,41)}
    for i,q0 in E.items():
        if i==0:continue
        S=[(w[k]*c.SHARE[k],r[k]*(pw[st[j][5+J]-st[i][5+J]] if state else 1),j,t) for k,j,t in q0]
        for v in range(st[i][0]):
            cost=sum(a*b for a,b,_,t in S if v in t)
            if not state:
                n=site[i][v][6+J];add,times=WAYS[how];cost=cost*pow(times,n,P) if times else cost+add*n
            q=defaultdict(int);q[at[i]]+=cost
            for a,_,j,t in S:
                if v in t:q[at[j]]-=a
            q=tuple(sorted((j,x%P) for j,x in q.items() if x%P))
            if q:R.add(q)
    few=sum(s[0]<=N-2 for s in st);ok,_,_,n=map(int,c.exact(R,few)[-1].split());return dict(begins=bool(ok),left=n if ok else 0,of=few)
def grid(a):return list(map(float,subprocess.run([f'{OUT}/held_grid',*map(str,a)],capture_output=True,text=True,check=True).stdout.split()))
def paper():
    n=128;k=2*np.pi*np.fft.fftfreq(n);g=2-2*np.cos(k);K=np.sqrt(g[:,None,None]+g[None,:,None]+g[None,None,:]);t=np.fft.ifftn(K).real[:,0,0];r=np.array([6,12,24]);print('light: the tie between two places falls by',[round(float(np.log2(t[a]/t[2*a])),2) for a in(6,12)],'powers of two for each doubling, 4 is exact. Size at 12 against 1/(pi^2 r^4):',round(float(-t[12]*np.pi**2*12**4),3))
    K=np.sqrt(g[:,None,None]+g[None,:,None]+g[None,None,:]+.25);t=np.fft.ifftn(K).real[:,0,0];print('with a mass of one half: the same doublings give',[round(float(np.log2(abs(t[a]/t[2*a]))),1) for a in(6,12)])
    lap=g[:,None,None]+g[None,:,None]+g[None,None,:];lap[0,0,0]=1;G=np.fft.ifftn(g[:,None,None]/lap*(lap!=0)).real[:,0,0];print('one tree of sources on a grid: the tie between two used links falls by',[round(float(np.log2((G[a]/G[2*a])**2)),2) for a in(6,12)],'powers of two for each doubling, 6 is exact. Chance that a link is used:',round(float(G[0]),4),'(1/3 is exact)')
    t=lambda n,e:round(np.linalg.det((lambda A:np.diag(A.sum(1))-A)(sum(np.outer(np.eye(n)[a],np.eye(n)[b])+np.outer(np.eye(n)[b],np.eye(n)[a]) for a,b in e))[1:,1:]))
    print('trees on four sites: path',t(4,[(0,1),(1,2),(2,3)]),'closed to a ring',t(4,[(0,1),(1,2),(2,3),(3,0)]),'| star',t(4,[(0,1),(0,2),(0,3)]),'with two ends joined',t(4,[(0,1),(0,2),(0,3),(1,2)]))
    m=8;I=lambda x,y,z:x%m+m*(y%m)+m*m*(z%m);Z=np.zeros((m**3,m**3))
    for x in range(m):
        for y in range(m):
            for z in range(m):
                for j in(I(x+1,y,z),I(x,y+1,z),I(x,y,z+1)):Z[I(x,y,z),j]=Z[j,I(x,y,z)]=1
    def ln(new):
        A=Z.copy()
        for a,b in new:A[a,b]=A[b,a]=1
        return np.linalg.slogdet((np.diag(A.sum(1))-A)[1:,1:])[1]
    L=np.linalg.pinv(np.diag(Z.sum(1))-Z);e=(I(0,0,0),I(1,1,0));f=(I(0,0,4),I(1,1,4));d=lambda a:np.eye(m**3)[a[0]]-np.eye(m**3)[a[1]];R=lambda a,b:d(a)@L@d(b)
    print('space weighted by its trees: far tie of two new links, minus one',float(np.exp(ln([e,f])+ln([])-ln([e])-ln([f]))-1),'by the formula',float(-R(e,f)**2/((1+R(e,e))*(1+R(f,f)))))
    for m,q,want in((4,1,1/82),(4,.1,1/8.83),(3,1,1/10)):print(m,'places in contact, q',q,'share of blank worlds',round(grid((-m,q,0,1000,400000,3,5))[3],4),'exact',round(want,4))
if __name__=='__main__':
    for o,d in(('combined','.'),('exact','../on_paper/bench'),('held_grid','.')):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{c.HERE}/{d}/{o}.cpp'],check=True)
    if MODE=='paper':paper()
    if MODE=='score':
        small=[(7,1),(8,0)];large=[(8,1),(9,0)];use=lambda k:range(4) if k else(2,)
        for s in small:DATA[s]=load(*s)
        J=[(*s,j,h,b) for s in small for j in use(s[1]) for h in WAYS for b in bases()]
        with Pool(4) as p:A=dict(zip(J,p.map(solve,J,chunksize=4)))
        for s in large:DATA[s]=load(*s)
        J2=[(*s,j,h,b) for s in large for j in use(s[1]) for h in WAYS for b in bases() if A[(s[0]-1,s[1],j,h,b)]['begins']];J3=[(*s,j,h,b) for s in large for j in use(s[1]) for h,b in(('in the state, any factor','any fixed factors'),('in the state, minus','+site +cell +holder'))]
        with Pool(3) as p:B=dict(zip(J2+J3,p.map(solve,J2+J3,chunksize=1)))
        DATA.clear();sizes=(12,24,48);T=defaultdict(dict);G=[(L,q,s,*{48:(6000,40,50),24:(20000,100,100),12:(40000,200,200)}[L],100*L+s+7) for q in(1,1/4,1/16) for L in reversed(sizes) for s in(0,1)]
        with Pool(4) as p:
            for a,o in zip(G,p.map(grid,G,chunksize=1)):T[f'q = 1/{round(1/a[1])}'][f'{a[0]} wide, from {"one tree" if a[2] else "blank"}']=o
        name=lambda x:f'{"source kept" if x[1] else "holding only"}, {x[0]} sites | {JOINT[x[2]]} | {x[3]} | {x[4]}'
        g={}
        for q,t in T.items():
            m=[np.mean([t[f'{L} wide, from {s}'][1] for s in('blank','one tree')]) for L in sizes];near=all(abs(t[f'{L} wide, from blank'][1]-t[f'{L} wide, from one tree'][1])<=.25*x for L,x in zip(sizes,m));C=np.mean([t[f'48 wide, from {s}'][4:] for s in('blank','one tree')],0)
            g[q]=dict(answer='not decided: the two starts differ' if not near else 'ends at some distance' if m[2]<m[1]/3 else 'goes on without end' if m[2]>.8*m[1] else 'not decided',largest_tree=m,reach_in_steps=float(sum(C)/C[0]),hold=t['48 wide, from blank'][0],trees_per_place=t['48 wide, from blank'][2],same_tree_at_1_2_4_8_16=[float(C[r-1]) for r in(1,2,4,8,16)])
        R=dict(changed_cost={'tried':len(A),'begin at the smaller size':[name(k) for k,v in A.items() if v['begins']],'begin at the larger size':{name(k):B[k] for k in J2 if B[k]['begins']}},put_in_the_state={name(k):B[k] for k in J3},grid=g)
        json.dump(R,open(f'{c.HERE}/one_state.json','w'),indent=1);print(json.dumps(R,indent=1))
