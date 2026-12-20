"""Size tests in a new sample. No pulse propagation or field input to admission."""
from support import *
from ballot import new_stream,qualify,compile_all
from coverage import run
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import shutil

def one(job):
    w,n,i=job
    path=w/str(i);path.mkdir(exist_ok=True)
    data=new_stream(path,w/'build',i,n,100000000 if n==32768 else 500000000)
    data.update(n=n,index=i)
    if data['ready']:
        data.update(ledger=prep(path,n,qualify),attempts=qualify.attempts)
    print('grown',i,n,data.get('time'),data['ready'],flush=True)
    dump(path/'result.json',data)
    return data

def audit(job):
    w,n,i=job;path=w/str(i)
    d=json.loads((path/'result.json').read_text())
    if not d['ready']:return d
    obs=run((path,i,'repair',None),n=n)
    def select(radius,column,required):
        rows=[r for j,r in obs['by_depth'].items() if int(j)>=radius]
        total=sum(v['total'] for v in rows);ok=sum(v[column] for v in rows)
        return dict(total=total,ok=ok,ratio=ok/total if total else None,passed=bool(total and ok>=required*total))
    return dict(**d,measurement=obs,wave=select(12,'wave',.99),both=select(21,'both',.95))

if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();dest=w/'scaling';dest.mkdir(exist_ok=True)
    jobs=[(dest,32768*2**((i-136)//2),i) for i in range(136,142)]
    if len(sys.argv)<3 or sys.argv[2]=='build':
        (dest/'build').mkdir(exist_ok=True);compile_all(dest/'build')
        with ProcessPoolExecutor(3) as pool:
            list(pool.map(one,jobs[::-1]))
    if len(sys.argv)<3 or sys.argv[2]=='score':
        with ProcessPoolExecutor(2) as pool:
            out=list(pool.map(audit,jobs))
        dump(w/'depth.json',out)
