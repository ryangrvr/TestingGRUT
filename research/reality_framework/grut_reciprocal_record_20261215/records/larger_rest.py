"""The end of the run of larger.py, which was cut off after two hours. LARGER.md, section 4.
python larger_rest.py scratch      about 50 minutes on four cores. Goes on from the last space each run had saved. Then: python larger.py scratch score"""
import sys,os,subprocess,time
from multiprocessing import Pool
OUT=os.path.abspath(sys.argv[1]);sys.argv=['larger.py',OUT,'none'];import larger as l
b=l.b;DONE={24:30000,32:20000}
def go(j):
    K,kind=j;warm,k,every=l.PLAN[K];t=time.time();w=[x for x in open(f'{OUT}/kept/trace_{K}_{kind}.txt') if x.startswith('w ')];assert len(w)==DONE[K]//2000+1
    f=f'{OUT}/rest_{K}_{kind}'
    with open(f+'.txt','w') as o,open(f+'.err','w') as e:q=subprocess.run([f'{OUT}/cells_ties',f'cells={l.NEW}',f'sites={b.V[l.NEW]}',f'things={K}',f'places={K}','fixed=1','ties=4000',f'warm={warm-DONE[K]}',f'every={every}',f'readings={k}',f'seed={26350000+100*K+len(kind)}',f'mu={2+1.47*K}','near=.01','wait=4e8','trace=2000'],input=w[-1][2:],stdout=o,stderr=e,text=True)
    if q.returncode:return (*j,q.returncode)
    new=[x for x in open(f+'.err') if x.startswith('w ')][1:];open(f'{OUT}/trace_{K}_{kind}.txt','w').writelines(w+new);os.replace(f+'.txt',f'{OUT}/both_{K}_{l.NEW}_{kind}.txt');print(j,round(time.time()-t),'s',flush=True);return (*j,0)
if __name__=='__main__':
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-w','-o',f'{OUT}/cells_ties',f'{l.HERE}/cells.cpp'],check=True);subprocess.run(['cp',f'{OUT}/cells_ties',f'{OUT}/cells'],check=True)
    with Pool(4) as p:print('failed:',[x for x in p.imap(go,[(K,k) for K in (32,24) for k in b.BEGIN]) if x[2]],flush=True)
    b.control(l.NEW)
