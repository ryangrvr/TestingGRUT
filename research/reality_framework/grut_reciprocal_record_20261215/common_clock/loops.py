"""Count magnetic flat directions exactly. Reconstruct the cycles used in admission.
Rank is over Q, by primitive integer row operations after fixing the birth tree.
This is a static diagnostic on the confirmed receipts, not changed trajectories.
"""
import argparse,itertools,math,hashlib,json,tempfile,subprocess
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from statistics import median
from prepare import HERE,P,compile_tools

def detours(p):
    # Same order as make_detours(3) in ../routed_metric/grow.cpp
    out=[]
    for b in range(6):
        if b//2==p//2:continue
        out.append([b,p,b^1])
        for c in range(b):
            if c//2 in (b//2,p//2):continue
            for path in sorted(itertools.permutations([p,b,b^1,c,c^1])):
                site=0;seen={0}
                for q in path:
                    bit=1 if p//2==q//2 else 2 if b//2==q//2 else 4
                    if (q in (p,b,c))==bool(site&bit):break
                    site^=bit
                    if site in seen:break
                    seen.add(site)
                else:
                    if site==1:out.append(path)
    return sorted(out,key=len)

ROUTES=[detours(q) for q in range(6)]
def admit(basis,row):
    while row:
        j=max(row)
        if j not in basis:
            basis[j]=row
            return True
        h=basis[j]
        a,b=h[j],row[j]
        if a!=1:row={e:a*v for e,v in row.items()}
        for e,v in h.items():
            y=row.get(e,0)-b*v
            if y:row[e]=y
            else:row.pop(e,None)
        if row and (a!=1 or abs(b)>1):
            d=math.gcd(*row.values())
            if d>1:row={e:z//d for e,z in row.items()}
    return False

def analyze(job,save=None):
    path,ref=job
    assert hashlib.sha256(path.read_bytes()).hexdigest()==ref["stream_sha256"]
    n,links,F,_=ref["counts"]
    ports=[[None]*6 for _ in range(n)]
    parent=[None]
    depth=[0]
    basis={};chords=set();extra=[];short=[];faces=0;occupied=set();tiles=[]
    def ascent(x,y):
        left,right=[],[]
        while x!=y:
            if depth[x]>=depth[y]:
                x,e=parent[x];left.append(e)
            else:
                y,e=parent[y];right.append(e)
        return left+[-k for k in right[::-1]]
    def shortest(x,y):
        # A diagnostic rerouting on the accepted prefix, before the new bond.
        q=deque([x]);seen={x:None}
        while q:
            v=q.popleft()
            for port in ports[v]:
                if port is None:continue
                t,k=port
                if t in seen:continue
                seen[t]=(v,k)
                if t==y:
                    steps=[]
                    while t!=x:
                        t,f=seen[t];steps.append(f)
                    return steps[::-1]
                q.append(t)
        raise ValueError("missing birth tree")
    def row(loop):
        return {abs(k):1 if k>0 else -1 for k in loop if abs(k) in chords}
    with path.open() as lines:
        for idx,line in enumerate(lines,1):
            a,p,b,_=map(int,line.split())
            # Sign in the current traversal direction, with canonical positive orientation.
            e=idx if p%2==0 else -idx
            if b==len(parent):
                parent.append((a,-e));depth.append(1+depth[a])
            else:
                chords.add(idx)
                square=False;found=False
                for route in ROUTES[p]:
                    if square and len(route)>3:break
                    v=a;loop=[-e]
                    for q in route:
                        if ports[v][q] is None: break
                        v,k=ports[v][q];loop.append(k)
                    else:
                        assert v==b
                        if len(loop)==4:
                            admit(basis,row(loop));faces+=1;square=True
                            # A disjoint switch's right side is at the positive end of this last bond.
                            base=a if p%2==0 else b
                            pos=b if p%2==0 else a
                            u,l=ports[base][route[0]];z,h=ports[pos][route[0]]
                            corners={a,b,u,z}
                            if occupied.isdisjoint(corners):
                                tiles.append((idx,abs(loop[2]),abs(h)))
                                occupied.update(corners)
                        else:
                            extra.append(loop);short.append(loop);found=True;break
                if not square and not found:
                    extra.append([-e]+ascent(a,b))
                    short.append([-e]+shortest(a,b))
            ports[a][p]=(b,e);ports[b][p^1]=(a,-e)
    assert faces==F and len(chords)==links-n+1
    if save is not None:
        with save.open("w") as out:
            for chain in short:print(len(chain),*chain,file=out)
    nullity=len(chords)-len(basis)
    assert len(tiles)==ref["counts"][3]
    def price(seq,table,all_paths=False):
        congestion=Counter();lengths=Counter()
        for loop in sorted(seq,key=len):
            if admit(table,row(loop)) or all_paths:
                congestion.update(map(abs,loop));lengths[len(loop)]+=1
        assert len(table)==len(chords) and sum(lengths.values())==(len(seq) if all_paths else nullity)
        demand=congestion.copy()
        for i,j,r in tiles:demand[r]+=congestion[i]+congestion[j]
        return dict(max_routed_load=max(demand.values(),default=0),
                    longer_than_6=sum(lengths.values())-lengths[6],longer_than_12=sum(v for k,v in lengths.items() if k>12),
                    longer_than_18=sum(v for k,v in lengths.items() if k>18),
                    longest=max(lengths,default=0),phase_slots=sum(congestion.values()),
                    max_edge_load=max(congestion.values(),default=0),edges_over_10=sum(x>10 for x in congestion.values()),
                    lengths=dict(lengths))
    return dict(seed=ref["seed"],vertices=n,cycles=len(chords),square_rank=len(basis),
                blind=nullity,blind_fraction=nullity/len(chords),blind_per_vertex=nullity/n,
                original=price(extra,basis.copy()),short=price(short,basis.copy()),all_short=price(short,basis.copy(),True))

def group(tmp,pool,ref,n):
    path=str(tmp/"arcs")
    subprocess.run([str(tmp/"reference"),n,str(len(ref)),str(ref[0]["seed"]),str(P),path],
                   check=True,stdout=subprocess.DEVNULL)
    d=list(pool.map(analyze,[(tmp/f"arcs{i}.txt",r) for i,r in enumerate(ref)]))
    return dict(medians={k:median(r[k] for r in d) for k in d[0] if k not in ("seed","original","short","all_short")},
                routes={t:{k:median(r[t][k] for r in d) for k in d[0][t] if k!="lengths"}
                        for t in ("original","short","all_short")},
                paths=d)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--output",type=Path,required=True)
    opts=p.parse_args()
    with tempfile.TemporaryDirectory() as work, ProcessPoolExecutor(opts.jobs) as pool:
        tmp=Path(work);compile_tools(tmp,"rest")
        groups=json.loads((HERE/"confirmation.json").read_text())
        result={n:group(tmp,pool,v["reference"],n) for n,v in groups.items()}
        opts.output.write_text(json.dumps(result,indent=1)+"\n")
