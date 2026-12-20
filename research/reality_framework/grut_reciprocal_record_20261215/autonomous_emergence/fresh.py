"""Additional streams disjoint from the earlier calibration and topology runs."""
from common import *
from ballot import new_stream, compile_all
from concurrent.futures import ProcessPoolExecutor

def one(job):
    z,i=job
    n=32768 if i<144 else 65536;path=z/str(i);path.mkdir(exist_ok=True)
    a=new_stream(path,z/'build',i,n,100000000 if n==32768 else 500000000)
    a.update(n=n,index=i)
    dump(path/'result.json',a)
    print('new',i,a['ready'],a.get('time'),flush=True)

if __name__=='__main__':
    z=Path(sys.argv[1]).resolve()/'new'
    (z/'build').mkdir(exist_ok=True,parents=True);compile_all(z/'build')
    with ProcessPoolExecutor(4) as pool:list(pool.map(one,[(z,i) for i in range(142,146)]))
