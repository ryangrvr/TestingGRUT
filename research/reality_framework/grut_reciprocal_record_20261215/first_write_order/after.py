"""Written after the freeze. python after.py scratch: builds worlds, then checks the derivation on the raw result with none of the engine's bookkeeping. Writes after.json."""
import sys,os,json,subprocess,itertools,collections,random
from concurrent.futures import ProcessPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__))
def get(D,**k):
    o=subprocess.run([f'{sys.argv[1]}/dump{D}']+[f'{a}={b}' for a,b in k.items()],capture_output=True,text=True,check=True).stdout.split('world\n')[1];C=[]
    for l in o.splitlines():x=l.split();C.append((list(map(int,x[:D+1])),list(map(int,x[D+1:2*D+2])),float(x[-1])))
    return C
def space(walls):# a set of open walls: is it closed, in how many pieces, and with what Euler number
    side=collections.Counter(s for w in walls for s in itertools.combinations(w,len(w)-1));p={v:v for w in walls for v in w}
    def find(x):
        while p[x]!=x:p[x]=p[p[x]];x=p[x]
        return x
    for w in walls:
        for v in w[1:]:p[find(v)]=find(w[0])
    n=[set() for _ in range(len(walls[0]))]
    for w in walls:
        for r in range(1,len(w)+1):n[r-1].update(itertools.combinations(w,r))
    return set(side.values())=={2},len({find(x) for x in p}),sum((-1)**i*len(x) for i,x in enumerate(n))
def study(j):
    name,D,clock,k=j;C=get(D,**k);random.seed(5);wall=collections.defaultdict(lambda:[[],[]]);maker=collections.Counter();seal=collections.Counter()
    for i,(v,w,t) in enumerate(C):
        for x in range(D+1):wall[tuple(sorted(v[:x]+v[x+1:]))][0 if w[x] else 1].append(i)
        read={v[x] for x in range(D+1) if not w[x]};wrote=set(v)-read
        for r in range(1,D):
            for s in itertools.combinations(sorted(v),r):maker[s]+=read<=set(s);seal[s]+=wrote<=set(s)
    R=dict(cells=len(C),each_wall_has_one_writer_and_one_reader=all(len(a)==1 and len(b)==1 for a,b in wall.values()),pieces_written_once=sum(x==1 for x in maker.values())/len(maker),pieces_sealed_once=sum(x==1 for x in seal.values())/len(seal),most_times_one_piece_was_written=max(maker.values()))
    kinds=collections.Counter(D+1-sum(w) for _,w,_ in C);R['cells_by_walls_read']=[kinds[i] for i in range(D+2)]
    after=collections.defaultdict(list);need=[0]*len(C)
    for a,b in wall.values():after[a[0]].append(b[0]);need[b[0]]+=1
    order=sorted(range(len(C)),key=lambda i:C[i][2]) if clock else []
    if not clock:# any order that respects who writes for whom will do: take one at random
        ready=[i for i in range(len(C)) if not need[i]];left=need[:]
        while ready:
            i=ready.pop(random.randrange(len(ready)));order.append(i)
            for z in after[i]:
                left[z]-=1
                if not left[z]:ready.append(z)
    R['nothing_read_before_it_is_written']=len(order)==len(C);place={c:i for i,c in enumerate(order)};R['nothing_read_before_it_is_written']&=all(place[a[0]]<place[b[0]] for a,b in wall.values())
    ends=sorted((place[a[0]],place[b[0]],w) for w,(a,b) in wall.items());S=[]
    for q in range(1,40):cut=len(C)*q//40;S.append(space([w for a,b,w in ends if a<=cut<b]))
    ball=2 if D==3 else 0
    R.update(stages=len(S),stages_where_space_is_closed=sum(x[0] for x in S),stages_where_space_is_in_one_piece=sum(x[1]==1 for x in S),stages_with_the_euler_number_of_a_sphere=sum(x[2]==ball for x in S),most_pieces_of_space_at_once=max(x[1] for x in S));return name,R
three=dict(target=4000,ka=-2,warm=4000,sweeps=1000,every=1000,src=1,steps=80);J=[('first write alone, 3',3,0,dict(three,kc=1.8,seed=27123701)),('both, 3',3,1,dict(three,kc=0,clock=1,seed=27123702)),('clock alone, 3',3,1,dict(three,kc=1.2,clock=1,once=0,seed=27123703)),('both, 4',4,1,dict(three,ka=-6,kc=-.6,clock=1,seed=27123704))]
if __name__=='__main__':
    os.makedirs(sys.argv[1],exist_ok=True)
    for d in(3,4):subprocess.run(['g++','-O3','-march=native','-std=c++17',f'-DD={d}','-o',f'{sys.argv[1]}/dump{d}',f'{HERE}/dump.cpp'],check=True)
    with Pool(2) as p:R=dict(p.map(study,J))
    json.dump(R,open(f'{HERE}/after.json','w'),indent=1)
    for k,v in R.items():print(k,json.dumps(v))
