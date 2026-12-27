"""The second frozen test of LUMPS.md, section 5: wider tubes, larger and fresh spacetimes. All else as in lumps.py.
python lumps_again.py run      a minute; writes lumps_again_runs.json
python lumps_again.py score    once; writes lumps_again.json"""
import sys,json
from functools import partial
from multiprocessing import Pool
WHAT=sys.argv[1];sys.argv=['lumps.py','n'];import lumps as l
MESHES=[(42+i,801+i) for i in range(12)]
if __name__=='__main__':
    if WHAT=='run':
        with Pool(4) as p:A=p.map(partial(l.one,r=1.1),MESHES[::-1],chunksize=1)
        json.dump(A,open(f'{l.HERE}/lumps_again_runs.json','w'),indent=1,default=float);print('done',len(A))
    if WHAT=='score':op=open;l.open=lambda f,*m:op(f.replace('lumps_runs.json','lumps_again_runs.json').replace('lumps.json','lumps_again.json'),*m);l.score()
