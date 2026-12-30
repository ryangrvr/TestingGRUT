"""The program's own coexistence jobs, unchanged, at depth 3 and with new draws. With the word chance: nets by chance at depth 3.5, other draws. Limits as published in TOGETHER.md section 4 and 6."""
from lib import *
import json
from multiprocessing import Pool
A2=cx.TWO;J=[('light','rows',(2,)*4,A2,3.,3000+s) for s in range(64)]+[('matter','rows',(2,)*4,A2,3.,3000+s) for s in range(24)]+[('matter','rows',(3,)*4,A2,3.,3000+s) for s in range(16)]+[('light','chance',(1.7,)*4,A2,3.,3000+s) for s in range(48)]+[('matter','chance',(8**.25,)*4,A2,3.,3000+s) for s in range(32)]
J+=[('light','chance',(1.7,1.7,1.7,3.4),A2,3.,3000+s) for s in range(32)]+[('matter','rows',(4,)*4,A2,3.,3000+s) for s in range(8)]+[('matter','chance',(32**.25,)*4,A2,3.,3000+s) for s in range(12)]+[('light','rows',(2,2,2,4),A2,3.,3000+s) for s in range(48)]
OUT='clean_runs.json'
if sys.argv[1:]==['chance']:# nets by chance once more, at 3.5, where the species count is clean
    OUT='clean_chance_runs.json';J=[(w,k,b,a,3.5,s+1000) for w,k,b,a,r,s in J if k=='chance']
if __name__=='__main__':
    for a in J:cx.world(a[1],a[2])
    R=[];t=time.time()
    with Pool(4) as p:
        for x in p.imap_unordered(cx.job,J,chunksize=1):
            R.append(x);json.dump(R,open(OUT,'w'))
            if len(R)%40==0:print(len(R),'of',len(J),'%.0fs'%(time.time()-t),flush=True)
    print('all done %.0fs'%(time.time()-t))
