"""The exact test of RECONNECT.md: reconnection that depends on what is held.
python reconnect.py scratch check     only rules whose counts were public before the freeze
python reconnect.py scratch score     the three candidates, once; writes reconnect.json"""
import sys,os,subprocess,json
from collections import defaultdict,Counter
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT,MODE=os.path.abspath(sys.argv[1]),sys.argv[2];P=2**61-1;inv=lambda a:pow(a,-1,P);DATA={}
Q=[int(x)%P for x in(271828182845904523,314159265358979323,141421356237309504,173205080756887729)]
FREE={1:1,4:Q[2],5:Q[3],6:Q[3]};pick=lambda ok:{**FREE,**{k+t:(Q[k-2] if t in ok else 0) for k in(2,3) for t in(0,10,20)}}
OLD={'combined rule':(pick((0,10,20)),()),'without the start together':({**pick((0,10,20)),6:0},()),'without reconnecting space':(pick(()),())}
NEW={'both hold, from different places':(pick((20,)),()),'both hold':(pick((10,20)),()),'parity':(pick((0,10,20)),(2,3,6))}# the last: a bit that turns at every reconnection and every start together
def load(N,keep):
    st=[];E=defaultdict(list)
    for l in subprocess.run([f'{OUT}/combined',str(N),str(keep),'1'],capture_output=True,text=True,check=True).stdout.splitlines():
        x=l.split()
        if x[0]=='n':st.append(tuple(map(int,x[2:])))# sites, cells, holding, symmetries, space
        else:E[int(x[1])].append((int(x[2]),int(x[3]),tuple(map(int,x[4:]))))
    return st,E
def groups(D,g,turn=()):# which states can reach each other, and whether the bit can come back turned
    st,E=D;up=list(range(len(st)));bit=[0]*len(st);odd=set()
    def find(a):
        path=[]
        while up[a]!=a:path.append(a);a=up[a]
        b=0
        for x in reversed(path):b^=bit[x];up[x]=a;bit[x]=b
        return a
    for i in E:
        for k,j,_ in E[i]:
            if not g[k]:continue
            a,b=find(i),find(j);d=bit[i]*(i!=a)^bit[j]*(j!=b)^(k%10 in turn)
            if a!=b:up[a]=b;bit[a]=d
            elif d:odd.add(a)
    R=[find(i) for i in range(len(st))];return R,{find(a) for a in odd}
def left(job):# the states left, for the part a blank world can reach (blank) or for the rest. sign -1: the part that changes sign when the bit turns
    N,keep,g,turn,sign,cost,blank,step=job;st,E=DATA[N,keep];R,_=groups(DATA[N,keep],g);mine=lambda i:(R[i]==R[0])==blank;rows=set()
    def row(S,c):
        r=defaultdict(int);r[i]+=c
        for w,j,at,z in S:
            w=w*inv(len(at))%P;r[j]-=w*z
            if cost=='back':r[i]+=w
        r=tuple(sorted((j,v%P) for j,v in r.items() if v%P))
        if r:rows.add(r)
    for i in E:
        if i==0 or not mine(i):continue# the blank smallest space is where a world begins
        S=[(g[k],j,at,sign if k%10 in turn else 1) for k,j,at in E[i] if g[k]]
        if step:
            for s in S:row([s],0)
            continue
        crowd=Counter(v for k,j,at in E[i] if k==1 for v in at)
        for v in range(st[i][0]):row([s for s in S if v in s[2]],crowd[v]*inv(4) if cost=='walls' else 0)
    small=[i for i in range(len(st)) if mine(i) and st[i][0]<=N-2];use=sorted(set(small)|{j for r in rows for j,_ in r},key=lambda i:(st[i][0],i));d=0 if blank else 1# elsewhere nothing begins, and the first column is a dummy
    if not rows:return True,len(small),len(small)
    at={i:k+d for k,i in enumerate(use)};y=list(map(int,subprocess.run([f'{OUT}/exact',str(len(small)+d)],input='\n'.join([str(len(rows))]+[f'{k} {at[j]} {v}' for k,r in enumerate(rows) for j,v in r]),capture_output=True,text=True,check=True).stdout.split()));return bool(y[0]),(y[3] if y[0] else 0)-d,len(small)
def facts(N,keep,g,turn):# what a blank world can reach: groups of states, spaces, reconnections
    st,E=D=DATA[N,keep];R,odd=groups(D,g,turn);small=[i for i in range(len(st)) if st[i][0]<=N-2];mine=lambda i:R[i]==R[0];C=defaultdict(int)
    for i in E:
        for k,j,_ in E[i]:
            if g[k]:C[i,j]+=1
    assert all(j not in E or C[i,j]*st[j][3]==C[j,i]*st[i][3] for i,j in C),'a step that cannot be undone'
    still={**g,**{k+t:0 for k in(2,3) for t in(0,10,20)}};T,_=groups(D,still);n=len({R[i] for i in small});same=n if not turn else 2*n-len({R[i] for i in small}&odd)
    return dict(groups=same,groups_from_blank=1,states=len(small),states_from_blank=sum(map(mine,small)),reconnections_from_blank=sum(k%10==2 and g[k]!=0 and mine(i) for i in E for k,_,_ in E[i]),spaces=len({x[4] for x in st}),spaces_from_blank=len({st[i][4] for i in range(len(st)) if mine(i)}),spaces_without_reconnecting=len({st[i][4] for i in range(len(st)) if T[i]==T[0]}),bit_can_come_back_turned=R[0] in odd)
def run(laws,sizes,pool,step=False):
    J=[];names=[]
    for n,(g,turn) in laws.items():
        for N,keep in sizes:
            for cost in('back',) if step else('back','walls'):
                for sign in((1,-1) if turn else(1,)):
                    for blank in(True,False):J.append((N,keep,g,turn,sign,cost,blank,step));names.append((n,N,keep,cost,sign,blank))
    J_,A=sorted(range(len(J)),key=lambda q:-J[q][0]-J[q][1]),{};B=pool.map(left,[J[q] for q in J_],chunksize=1);A={names[q]:b for q,b in zip(J_,B)};R={}
    for n,(g,turn) in laws.items():
        for N,keep in sizes:
            f=facts(N,keep,g,turn)
            for cost in('back',) if step else('back','walls'):
                b=[A[n,N,keep,cost,z,True] for z in((1,-1) if turn else(1,))];o=[A[n,N,keep,cost,z,False] for z in((1,-1) if turn else(1,))]
                here=sum(x[1] for x in b) if not turn or f['bit_can_come_back_turned'] else b[0][1];f[cost]=dict(begins=b[0][0],left_from_blank=here,left_anywhere=sum(x[1] for x in b+o))
            R[f'{n} | {"source kept" if keep else "holding only"} | {N} sites']=f
    return R
SIZES=[(8,0),(9,0),(7,1),(8,1)]
def verdict(R,n,keep):
    a,b=[R[f'{n} | {"source kept" if keep else "holding only"} | {N} sites'] for N,k in SIZES if k==keep];out={}
    for cost in('back','walls'):
        x,y=a[cost],b[cost];out[cost]='closed: a blank world cannot begin' if not y['begins'] else 'closed: one state' if y['left_from_blank']<=1 else 'closed: no reconnection' if not b['reconnections_from_blank'] else 'not decided: fewer states in larger spaces' if y['left_from_blank']<x['left_from_blank'] else 'open: more than one state so far'
    return out
if __name__=='__main__':
    for o,d in(('combined','.'),('exact','../on_paper/bench')):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{HERE}/{d}/{o}.cpp'],check=True)
    if MODE=='check':
        for s in((7,0),(8,0),(7,1)):DATA[s]=load(*s)
        with Pool(4) as p:
            for step in(True,False):
                print('every step by itself' if step else 'one equation at every site')
                for k,f in run(OLD,list(DATA),p,step).items():
                    if step:assert f['back']['left_anywhere']==f['groups'] and f['back']['left_from_blank']==1,(k,f)
                    print(' ',k,'|',{c:f[c] for c in('back','walls') if c in f},'groups',f['groups'],'reconnections',f['reconnections_from_blank'],'spaces',f['spaces_from_blank'],'of',f['spaces'],'without reconnecting',f['spaces_without_reconnecting'])
    if MODE=='score':
        for s in SIZES:DATA[s]=load(*s)
        with Pool(3) as p:
            R={**run({n:NEW[n] for n in('both hold','parity')},SIZES,p),**run({n:NEW[n] for n in('both hold, from different places',)},[s for s in SIZES if s[1]],p)}
        V={f'{n} | {"source kept" if k else "holding only"}':verdict(R,n,k) for n in NEW for k in(1,0) if k or 'different' not in n};json.dump(dict(verdict=V,counts=R),open(f'{HERE}/reconnect.json','w'),indent=1);print(json.dumps(V,indent=1))
