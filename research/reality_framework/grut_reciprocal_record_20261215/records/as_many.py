"""The frozen test of AS_MANY.md: 48 and 96 kinds.
python as_many.py scratch old run      about half an hour on four cores. old: the scratch folder of longer.py, for 24 and 32 kinds
python as_many.py scratch old score    once; writes as_many.json"""
import sys,os,json,subprocess
import numpy as np
from multiprocessing import Pool
OUT,OLD,MODE=os.path.abspath(sys.argv[1]),os.path.abspath(sys.argv[2]),sys.argv[3];sys.argv=['larger.py',OUT,'none'];import larger as l
b=l.b;N=(2010,4144);KINDS=(48,96)
def points(f,n):z=l.read(open(f).read());return b.facts(z,n)
def score():
    R=dict(readings={},less_ordinary={});o={n:b.facts(l.read(''.join(b.sphere(b.V[n],9000+i) for i in range(16))),n)['points'] for n in N};met=True
    for K in(24,32,*KINDS):
        for n in N:
            p=[points(f'{OUT if K in KINDS else OLD}/both_{K}_{n}_{k}.txt',n) for k in b.BEGIN];q=[x['points'] for x in p];w=[x['crowd'] for x in p];R['readings'][f'{K} of each, {n} cells']=dict(points=q,crowd=w,later_less_earlier=[x['later_less_earlier'] for x in p],from_6_to_12_steps=[x['within'][12]/x['within'][6] for x in p],busiest=[x['busiest'] for x in p]);R['less_ordinary'][f'{K} of each, {n} cells']=float(np.mean(q)-o[n])
            if K in KINDS:met&=abs(q[0]-q[1])<=4 and abs(w[0]-w[1])<=1
    d=R['less_ordinary']['96 of each, 4144 cells']-R['less_ordinary']['48 of each, 4144 cells'];R.update(ordinary=o,beginnings_meet=bool(met),gap_96_less_48=d,verdict='not decided: the beginnings differ' if not met else 'it levels off' if abs(d)<=2 else 'it falls further behind' if d<0 else 'it turns back');return R
if __name__=='__main__':
    for o,p in(('cells','cells.cpp'),('reach','../on_paper/reach.cpp'),('reach_120','../on_paper/reach.cpp')):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{l.HERE}/{p}'],check=True)
    if MODE=='run':
        with Pool(4) as p:print('failed:',[x for x in p.imap(b.go,[(K,n,k) for n in reversed(N) for K in reversed(KINDS) for k in b.BEGIN],chunksize=1) if x[3]],flush=True)
    if MODE=='score':R=score();json.dump(R,open(f'{l.HERE}/as_many.json','w'),indent=1);print(json.dumps(R,indent=1))
