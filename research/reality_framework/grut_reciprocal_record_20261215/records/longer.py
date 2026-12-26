"""The frozen test of LONGER.md: the four runs of LARGER.md go on, for a number of sweeps fixed beforehand.
python longer.py from to run      from: the folder of larger.py. to: a new folder. About two hours on four cores
python longer.py from to score    once; writes longer.json"""
import sys,os,json,glob,shutil,subprocess,time
from multiprocessing import Pool
OLD,OUT,MODE=os.path.abspath(sys.argv[1]),os.path.abspath(sys.argv[2]),sys.argv[3];sys.argv=['larger.py',OUT,'none'];import larger as l
b=l.b;NEW=l.NEW;PLAN={24:(17000,20,250),32:(14000,20,200)}# sweeps to settle, readings, sweeps between them
def go(j):
    K,kind=j;warm,k,every=PLAN[K];t=time.time();f=f'{OUT}/rest_{K}_{kind}'
    with open(f+'.txt','w') as o,open(f'{OUT}/trace_{K}_{kind}.txt','w') as e:q=subprocess.run([f'{OUT}/cells',f'cells={NEW}',f'sites={b.V[NEW]}',f'things={K}',f'places={K}','fixed=1','ties=4000',f'warm={warm}',f'every={every}',f'readings={k}',f'seed={26360000+100*K+len(kind)}',f'mu={2+1.47*K}','near=.01','wait=4e8','trace=1000'],stdin=open(f'{OUT}/first_{K}_{NEW}_{kind}.txt'),stdout=o,stderr=e,text=True)
    if q.returncode:return (*j,q.returncode)
    os.replace(f+'.txt',f'{OUT}/both_{K}_{NEW}_{kind}.txt');print(j,round(time.time()-t),'s',flush=True);return (*j,0)
def prepare():
    os.makedirs(OUT)
    for f in glob.glob(f'{OLD}/both_*')+glob.glob(f'{OLD}/first_*')+glob.glob(f'{OLD}/none_*'):
        if f'_{NEW}_' not in f:shutil.copy(f,OUT)
    for K in b.KINDS:
        for k in b.BEGIN:x=open(f'{OLD}/both_{K}_{NEW}_{k}.txt').readlines();assert len(x)==20;open(f'{OUT}/first_{K}_{NEW}_{k}.txt','w').write(x[-1])# each goes on from its last reading
    for o,p in(('cells','cells.cpp'),('reach','../on_paper/reach.cpp'),('reach_120','../on_paper/reach.cpp')):subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/{o}',f'{l.HERE}/{p}'],check=True)
def score():
    b.read=l.read;R=l.score();A={k:'two states: the beginnings stay apart' if not v['the two beginnings meet'] else 'holds' if all(v.values()) else 'does not hold' for k,v in R['checks'].items()};a=[x=='holds' for x in A.values()]
    R['answers']=A;R['settling']={k.replace('2000','1000'):v for k,v in R['settling'].items()}
    R['verdict']='the control does not fail' if all(R['control_nothing_held'].values()) else {(1,1):'the state holds',(0,1):'the number of kinds needed goes up',(1,0):'only 24 kinds hold',(0,0):'does not hold'}[int(a[0]),int(a[1])];return R
if __name__=='__main__':
    if MODE=='run':
        prepare()
        with Pool(4) as p:print('failed:',[x for x in p.imap(go,[(K,k) for K in b.KINDS for k in b.BEGIN]) if x[2]],flush=True)
    if MODE=='score':R=score();json.dump(R,open(f'{l.HERE}/longer.json','w'),indent=1);print(json.dumps({k:R[k] for k in('verdict','answers','checks','control_nothing_held','spread_over_mean','settling','beginnings','comparison')},indent=1))
