"""Small checks for ONE_PICTURE.md. Fifteen seconds, one core.    python picture.py"""
import sys,json,os,itertools
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));sys.argv=['light.py','.','none'];sys.path.insert(0,HERE);import light as l
R={}
# 1. one cell with four walls. Plain giving and receiving: how many of the 16 ways balance? Turns in space, the smallest on each wall: how many states add up to no turn at all?
R['ways to give and receive over four walls, and those that balance']=[16,sum(sum(x)==0 for x in itertools.product((1,-1),repeat=4))]
s=[np.array(m,complex)/2 for m in([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])];I=np.eye(2);on=lambda m,k:np.kron(np.kron(np.kron(*(m if i==k else I for i in(0,1))),m if k==2 else I),m if k==3 else I);T=[[on(m,k) for m in s] for k in range(4)];J=[sum(T[k][a] for k in range(4)) for a in range(3)];C=sum(j@j for j in J);e,v=np.linalg.eigh(C);Z=v[:,abs(e)<1e-9];R['turns in space on four walls: states, and those that add up to no turn']=[16,int(Z.shape[1])]
eps=lambda A,B,D:sum((1 if (a,b,d) in((0,1,2),(1,2,0),(2,0,1)) else -1)*A[a]@B[b]@D[d] for a,b,d in itertools.permutations(range(3)));V=Z.conj().T@eps(T[0],T[1],T[2])@Z;R['the volume of such a cell, up to a factor: its possible values']=[round(float(x),4) for x in np.linalg.eigvalsh(V)]
up,dn=np.eye(2);pair=np.kron(up,dn)-np.kron(dn,up)
def lines(p):# the four walls joined two by two
    t=np.zeros((2,)*4)
    for i in itertools.product((0,1),repeat=4):t[i]=np.prod([pair[2*i[a]+i[b]] for a,b in p])
    return t.ravel()
A=np.array([lines(p) for p in(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))]);R['three ways to join four walls two by two: how many are independent, and do they span all balanced states']=[int(np.linalg.matrix_rank(A)),bool(np.linalg.matrix_rank(np.vstack([A,Z.T]))==2)]
# 2. in how many dimensions are there as many independent turns as directions?
R['dimensions in which turns and directions are equally many, up to 50']=[d for d in range(2,51) if d*(d-1)//2==d]
# 3. what a place out of balance writes around it. Shells of cells around it: does the count over the whole shell always give the charge? And over half of the shell?
n,walls,rings=l.space(l.sphere(1280,31));nb=[[] for _ in range(n)]
for i,(a,d) in enumerate(walls):nb[a].append((i,d,1));nb[d].append((i,a,-1))
rng=np.random.default_rng(2);s=l.start(n,walls,1);x0=0;far=np.full(n,-1);far[x0]=0;q=[x0]
for x in q:
    for _,y,_ in nb[x]:
        if far[y]<0:far[y]=far[x]+1;q.append(y)
end=int(np.argmax(far));x=x0;path=[];at={x0:0}
while x!=end:# one line of giving turned round, from the first place to the farthest: one is now short, the other has too much
    o=[(i,y) for i,y,g in nb[x] if s[i]*g>0 and i not in set(path)] or [(i,y) for i,y,g in nb[x] if s[i]*g>0];i,y=o[rng.integers(len(o))];s[i]*=-1;path.append(i);x=y
def total(c):return sum(s[i]*g for i,_,g in nb[c])
start_=(total(x0),total(end),sum(abs(total(c)) for c in range(n)))
def halves(r):# walls that lead out of the ball of radius r, and one half of them that hangs together
    W=[(i,1 if far[walls[i][0]]==r else -1) for i in range(len(walls)) if {far[walls[i][0]],far[walls[i][1]]}=={r,r+1}];own={i:(walls[i][0] if far[walls[i][0]]==r else walls[i][1]) for i,_ in W};A={}
    d={own[W[0][0]]:0};z=[own[W[0][0]]]
    for x in z:
        for _,y,_ in nb[x]:
            if y not in d and far[y] in(r,r-1,r+1):d[y]=d[x]+1;z.append(y)
    o=sorted(W,key=lambda t:d.get(own[t[0]],99));return W,o[:len(o)//2]
S_={r:halves(r) for r in(2,4,6)};rec={r:([],[]) for r in S_};ringw=[(np.array([w for w,_ in r]),np.array([g for _,g in r])) for r in rings]
for t in range(700):# the rest of the world turns and turns, by chance
    for p in rng.integers(len(rings),size=len(rings)):
        w,g=ringw[p]
        if abs((s[w]*g).sum())==len(w) and rng.random()<.5:s[w]*=-1
    if t>60:
        for r,(W,H) in S_.items():rec[r][0].append(sum(s[i]*g for i,g in W));rec[r][1].append(sum(s[i]*g for i,g in H))
R['a place that is short, one with too much, and all the imbalance there is']=[int(x) for x in start_]
R['read over a whole shell r steps out: always the same number? Over half a shell: its mean and how much it varies']={r:[sorted(set(int(x) for x in a)),round(float(np.mean(b)),2),round(float(np.std(b)),2),len(S_[r][0])] for r,(a,b) in rec.items()}
json.dump(R,open(f'{HERE}/picture.json','w'),indent=1)
for k,v in R.items():print(k,':',v)
