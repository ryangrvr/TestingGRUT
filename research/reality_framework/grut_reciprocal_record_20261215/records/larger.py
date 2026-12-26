"""The frozen test of LARGER.md: the test of BOTH_HOLD.md once more, at twice the size.
python larger.py scratch run      about an hour and a half on four cores. The scratch folder must hold the runs of both.py at 4,144 and 8,300 cells
python larger.py scratch score    once; writes larger.json"""
import sys,os,json,subprocess,time,tempfile
import numpy as np
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));OUT,MODE=os.path.abspath(sys.argv[1]),sys.argv[2];sys.argv=['both.py',OUT,'none'];import both as b
NEW=16600;b.V[NEW]=2560;b.N=[4144,8300,NEW];PLAN={24:(31000,20,250),32:(24000,20,200)}# sweeps to settle, readings, sweeps between them
def go(j):
    K,kind=j;seed=26300000+100*K+len(kind);warm,k,every=PLAN[K];t=time.time();first=b.begin(kind,NEW,seed);open(f'{OUT}/first_{K}_{NEW}_{kind}.txt','w').write(first);print(j,'begins after',round(time.time()-t),'s',flush=True)
    with open(f'{OUT}/trace_{K}_{kind}.txt','w') as e:q=subprocess.run([f'{OUT}/cells',f'cells={NEW}',f'sites={b.V[NEW]}',f'things={K}',f'places={K}','fixed=1',f'warm={warm}',f'every={every}',f'readings={k}',f'seed={seed}',f'mu={2+1.47*K}','near=.01','wait=4e8','trace=2000'],input=first,stdout=subprocess.PIPE,stderr=e,text=True)
    if q.returncode:return (*j,q.returncode)
    open(f'{OUT}/both_{K}_{NEW}_{kind}.txt','w').write(q.stdout);print(j,round(time.time()-t),'s',flush=True);return (*j,0)
def read(t):# as in both.py, on four cores, and with the cells out to 120 steps in place of 40
    x=t.splitlines(True);p=[]
    for i in range(4):f=tempfile.TemporaryFile('w+');f.writelines(x[len(x)*i//4:len(x)*(i+1)//4]);f.seek(0);p.append(subprocess.Popen([f'{OUT}/reach_120','120'],stdin=f,stdout=subprocess.PIPE,text=True))
    z=[list(map(float,l.split())) for q in p for l in q.communicate()[0].splitlines()];assert len(z)==len(x) and not any(q.returncode for q in p);return np.array(z)
def spread(f):P=np.concatenate([np.ones((len(z:=b.read(open(f).read())),1)),z[:,6:]],1);assert (P.sum(1)>.995*z[:,0]).all();P/=P.sum(1)[:,None];r=np.arange(P.shape[1]);m=(P*r).sum(1);return float((np.sqrt((P*r**2).sum(1)-m**2)/m).mean())
def score():
    R=b.score();R['spread_over_mean']={};R['settling']={}
    for K in b.KINDS:
        s=[spread(f'{OUT}/both_{K}_{NEW}_{k}.txt') for k in b.BEGIN];R['spread_over_mean'][f'{K} of each']=s;R['checks'][f'{K} of each']['not stretched, and not crumpled']=all(.27<=x<=.36 for x in s)
        for k in b.BEGIN:z=b.read(''.join(l[2:] for l in open(f'{OUT}/trace_{K}_{k}.txt') if l.startswith('w ')));R['settling'][f'{K} of each, from {k}, every 2000 sweeps']=[round(float(x),1) for x in z[:,2]-100/3*np.log(z[:,0]/NEW)]
    A=R['checks'];R['answers']={k:'not decided: the beginnings differ' if not v['the two beginnings meet'] else 'holds' if all(v.values()) else 'does not hold' for k,v in A.items()};c=R['control_nothing_held'];a=list(R['answers'].values())
    R['verdict']='the control does not fail' if all(c.values()) else 'the state holds' if all(x=='holds' for x in a) else 'not decided' if any(x.startswith('not') for x in a) else 'the number of kinds needed goes up' if a==['does not hold','holds'] else 'does not pass';return R
if __name__=='__main__':
    if MODE=='run':
        subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/cells',f'{HERE}/cells.cpp'],check=True)
        with Pool(4) as p:print('failed:',[x for x in p.imap(go,[(K,k) for K in b.KINDS for k in b.BEGIN]) if x[2]])
        b.control(NEW)
    if MODE=='score':subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/reach_120',f'{HERE}/../on_paper/reach.cpp'],check=True);b.read=read;R=score();json.dump(R,open(f'{HERE}/larger.json','w'),indent=1);print(json.dumps({k:R[k] for k in('verdict','answers','checks','control_nothing_held','spread_over_mean','settling','beginnings','comparison')},indent=1))
