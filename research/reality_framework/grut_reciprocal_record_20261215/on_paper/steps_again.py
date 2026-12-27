"""The second frozen test of LAW_OF_STEPS.md, section 7: longer boxes, fresh spacetimes, and every box checked to be full beforehand.
python steps_again.py boxes    before the freeze: are the boxes full? Reads no answers
python steps_again.py run      about six minutes on four cores; writes steps_again_runs.json
python steps_again.py score    once; writes steps_again.json"""
import sys,os,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));WHAT=sys.argv[1];sys.argv=['steps.py','none'];import steps as s
import numpy as np
from multiprocessing import Pool
near=s.closed_box;s.closed_box=lambda X,box,r=None:near(X,box,r or 2.8)
JOBS=[('size only',3,16,k) for k in range(411,417)]+[('links',4,18,k) for k in range(401,403)]+[('links',3,24,k) for k in range(403,411)]+[('uneven steps',3,16,k) for k in range(431,435)]
def full(j):
    a,l,seed=j[1:];rng=np.random.default_rng(seed);box=np.array([a,a,a,l],float);X=rng.random((int(round(box.prod())),4))*box;V,Z=s.closed_box(X,box);Q=X[V]+Z*box;return j,float(abs(np.linalg.det(Q[:,1:]-Q[:,:1])).sum()/24/box.prod()-1)
if __name__=='__main__':
    if WHAT=='boxes':
        with Pool(4) as p:r=p.map(full,JOBS,chunksize=1)
        print(len(r),'boxes, worst',max(abs(v) for _,v in r),[j for j,v in r if abs(v)>1e-9])
    if WHAT=='run':
        R=[]
        with Pool(4) as p:
            for r in p.imap_unordered(s.world,JOBS,chunksize=1):R.append(r);json.dump(R,open(f'{s.HERE}/steps_again_runs.json','w'));print(r['arm'],r['box'],r['seed'],round(r['seconds']),'s',flush=True)
        print('done')
    if WHAT=='score':
        op=open;H=s.HERE
        class away(dict):pass
        s.open=lambda f,*m:op(f.replace('steps_runs.json','steps_again_runs.json').replace('steps.json','steps_again.json'),*m);s.score()
