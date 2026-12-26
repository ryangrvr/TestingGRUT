"""A quick test for any candidate law that has one equation at every place. Exact on small spaces, no world is grown.
python bench.py [scratch]
A law says, for a place in a space: cost x state = sum of weight x state over the writings there. The question: is there a state that is one at the first cell and obeys the law at every place of every space?
First with spaces of up to 9 sites, then, out of sample, with 10. The arithmetic is exact, modulo a large prime, so there is no tolerance. "yes" means that a world can begin. Printed next to it is how many independent states are left on small spaces, once everything on the larger ones is taken out. One means that nothing can happen.
To try another law, add a line to LAWS. Under a minute on four cores"""
import sys,os,subprocess,tempfile
from collections import Counter,defaultdict
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor as Pool
import numpy as np
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__));OUT=sys.argv[1] if len(sys.argv)>1 else tempfile.mkdtemp();TOP,MIN=map(int,os.environ.get('BENCH_SIZE','10,0').split(','));LIST=f'{OUT}/spaces{TOP}_{MIN}.txt'# largest size, and see spaces.cpp
for o in('exact',):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{o}.cpp'],check=True)
if not os.path.exists(LIST):
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/spaces',f'{HERE}/spaces.cpp'],check=True)
    with open(LIST,'w') as f:subprocess.run([f'{OUT}/spaces',str(TOP),str(MIN)],stdout=f,check=True)
V=[];cells={};W=defaultdict(dict)
for l in open(LIST):
    x=l.split()
    if x[0]=='s':
        V.append(int(x[2]))
        if len(x)>5:cells[int(x[1])]=[tuple(map(int,x[i:i+4])) for i in range(5,len(x),4)]
    else:W[int(x[1])][int(x[2])]=list(zip(map(int,x[4::2]),map(int,x[5::2])))
V=np.array(V);assert [int((V==n).sum()) for n in(5,6,7,8,9)]==[1,2,5,39,1296]# the known numbers of such spaces
def writings(i):# each writing: walls read, space reached, and the part each site plays. a: a site of the wall that is split or left over, t: of the triangle, x: at the two ends of the link, c: the site in the middle
    c=[frozenset(x) for x in cells[i]];full=defaultdict(list);pos=Counter();S=set(c);out=[]
    for n,x in enumerate(c):
        for k in(1,2,3,4):
            for t in combinations(sorted(x),k):full[t].append(n)
    def take(k,read,part):
        j={W[i][n][pos[n]] for n in read};assert len(j)==1 and min(j)[0]==k
        for n in read:pos[n]+=1
        out.append((k,min(j)[1],part,read))
    for n in range(len(c)):take(1,[n],dict.fromkeys(c[n],'a'))
    for t in sorted(full):
        q=full[t];u=tuple(sorted(set().union(*(c[n] for n in q))-set(t)))
        if len(t)==3 and u not in full:take(2,q,{**dict.fromkeys(t,'t'),**dict.fromkeys(u,'x')})
        if len(t)==2 and len(q)==3 and u not in full:take(3,q,{**dict.fromkeys(t,'x'),**dict.fromkeys(u,'t')})
        if len(t)==1 and len(q)==4 and frozenset(u) not in S:take(4,q,{**dict.fromkeys(u,'a'),t[0]:'c'})
    assert all(pos[n]==len(W[i][n]) for n in W[i]);return out
def places(kind):# the different equations: space, crowd at the place, writings by kind and part
    out=[]
    for i in cells:
        if V[i]==5:continue# the first cell is where a world begins
        w=writings(i);seen=set()
        if kind=='wall':P=[(1,Counter((k,'w',j) for k,j,_,read in w if n in read)) for n in range(len(cells[i]))]
        else:P=[(sum(v in x for x in cells[i]),Counter((k,part[v],j) for k,j,part,_ in w if v in part)) for v in range(V[i])]
        for m,r in P:
            key=(m,tuple(sorted(r.items())))
            if key not in seen:seen.add(key);out.append((i,m,r))
    return out
P=2**61-1
def mod(x):x=F(x);return x.numerator*pow(x.denominator,-1,P)%P
# p and q are the only two weights that matter: p for writing and sealing a site, q for the two writings that reconnect. The weights 1, 1, q, p stand for all others with the same p and q
def wall(p,q):return 'wall',lambda m,r,w:F(1),{(1,'w'):F(1),(2,'w'):F(1,2),(3,'w'):F(q)/3,(4,'w'):F(p)/4}# one equation at every wall. A writing is shared alike by the walls it reads
def site(p,q,triangle=F(1,4),each=0):# one equation at every site. `triangle`: share of a reconnecting writing at each site of its triangle. `each`: a cost for each open site
    t=F(triangle);x=(1-3*t)/2;return 'site',lambda m,r,w:F(m,4)+F(each),{(1,'a'):F(1,4),(2,'t'):t,(2,'x'):x,(3,'t'):F(q)*t,(3,'x'):F(q)*x,(4,'a'):F(p)/4,(4,'c'):F(0)}
def even(law):# a control that has to pass. The cost at a place is the whole weight of the writings there, so the state that is the same for every space obeys it at every place. That state gives typical space
    kind,_,w=law;return kind,lambda m,r,w:sum(w.get((k,s),0)*c for (k,s,j),c in r.items()),w
p,q=F(1,20),F(1,25);p2,q2=F(271828,3141593),F(-141421,1732051)
LAWS={'control that must pass, at walls':even(wall(p2,q2)),'control that must pass, at sites':even(site(p2,q2,F(1,5))),'control that must pass, at sites, shared by the triangle':even(site(p2,q2,F(1,3))),'control that must pass, at walls, without reconnecting':even(('wall',0,{(1,'w'):F(1),(4,'w'):p2/4})),
    'every wall':wall(p,q),'every wall, other weights':wall(p2,q2),'every wall, reconnecting off':('wall',wall(p,0)[1],{(1,'w'):F(1),(4,'w'):p/4}),
    'every site, shared by walls':site(p,q),'every site, shared by walls, other weights':site(p2,q2),'every site, shared alike by five sites':site(p,q,F(1,5)),'every site, shared by the two ends':site(p,q,0),
    'every site, shared by the triangle':site(p,q,F(1,3)),'every site, shared by the triangle, other weights':site(p2,q2,F(1,3)),'every site, shared by the triangle, a cost for each site':site(p2,q2,F(1,3),F(17,29))}
def begins(job):
    name,N=job;kind,cost,weight=LAWS[name];R=[e for e in EQ[kind] if V[e[0]]<N];out=[str(len(R))];w={a:mod(-b) for a,b in weight.items()};use=sorted({0}|{i for i,_,_ in R}|{j for _,_,r in R for (k,s,j) in r if w.get((k,s))},key=lambda i:(V[i],i));at={i:n for n,i in enumerate(use)};few=int(sum(V[i]<=N-2 for i in use))# the small spaces: at least two sites fewer than the largest
    for n,(i,m,r) in enumerate(R):
        out.append(f'{n} {at[i]} {mod(cost(m,r,weight))}');out+=[f'{n} {at[j]} {w[k,s]*c%P}' for (k,s,j),c in r.items() if w.get((k,s))]
    return (few,)+tuple(map(int,subprocess.run([f'{OUT}/exact',str(few)],input='\n'.join(out),capture_output=True,text=True,check=True).stdout.split()))
if __name__=='__main__':
    EQ={k:places(k) for k in('wall','site')};print({k:len(v) for k,v in EQ.items()},'different equations')
    J=[(n,N) for n in LAWS for N in(9,10)]
    with Pool(4) as pool:R=dict(zip(J,pool.map(begins,J)))
    for n in LAWS:print(f'{n:58s}','   '.join(f'{N} sites: {("no ","yes")[R[n,N][1]]}, left on spaces of up to {N-2}: {R[n,N][4] if R[n,N][1] else 0} of {R[n,N][0]}' for N in(9,10)))
    assert all(R[n,N][1] for n in LAWS if 'must pass' in n for N in(9,10)),'a control failed'
