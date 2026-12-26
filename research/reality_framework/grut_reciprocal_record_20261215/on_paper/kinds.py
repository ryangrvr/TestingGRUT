"""The law on kinds of space, for CHALLENGE.md section 6: two spaces are the same kind if they differ only by blank places written into cells.
python kinds.py scratch      seconds; scratch holds the program `loose`. Writes kinds.json"""
import sys,os,json,subprocess
from collections import defaultdict,Counter
import numpy as np
OUT=os.path.abspath(sys.argv[1]);HERE=os.path.dirname(os.path.abspath(__file__));R={}
for N in(7,8):
    st={};E=defaultdict(list)
    for l in subprocess.run([f'{OUT}/loose',str(N)],capture_output=True,text=True,check=True).stdout.splitlines():
        x=l.split()
        if x[0]=='n':st[int(x[1])]=tuple(map(int,x[2:]))# places, cells, holding, symmetries
        else:E[int(x[1])].append((int(x[2]),int(x[3])))
    up=list(range(len(st)))
    def find(x):
        while up[x]!=x:up[x]=up[up[x]];x=up[x]
        return x
    for i in E:
        for k,j in E[i]:
            if k in(1,4):
                a,b=sorted((find(i),find(j)),key=lambda z:(st[z][0],z));up[b]=a
    core=defaultdict(list)
    for i in E:core[find(i)].append(i)
    least=Counter(sum(1 for i in v if st[i][0]==min(st[k][0] for k in v)) for v in core.values())# does each kind have one smallest space?
    S=defaultdict(set)
    for i in E:
        for k,j in E[i]:
            a,b=find(i),find(j)
            if a!=b:S[a].add((k,b))
    inside={a for a in core};back={2:3,3:2,5:(5,6),6:(5,6)};one_way=[(a,k,b) for a in S for k,b in S[a] if b in inside and not any(z==a for _,z in S[b])]
    seen={find(0)};q=[find(0)]
    while q:
        a=q.pop()
        for _,b in S[a]|{(0,c) for c in S if any(z==a for _,z in S[c])} if N==7 else S[a]:
            if b in inside and b not in seen:seen.add(b);q.append(b)
    R[f'{N} sites']=dict(spaces=len(E),kinds=len(core),kinds_with_one_smallest_space=least[1],steps_that_have_no_way_back=len(one_way),reached_from_blank=len(seen),blank_kinds=sum(st[a][2]==0 for a in core))
json.dump(R,open(f'{HERE}/kinds.json','w'),indent=1);print(json.dumps(R,indent=1))
