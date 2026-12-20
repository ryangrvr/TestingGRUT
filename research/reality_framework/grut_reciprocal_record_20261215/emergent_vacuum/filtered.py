"""Diagnostic only. Longer input preparation and a plane scan after requalification."""
from support import *
from fronts import propagate
from ballot import qualify
from scan import sweep,bands,save_scan
from concurrent.futures import ProcessPoolExecutor
import shutil

def low(job):
    w,arm,kind,l=job
    loc=w/'new' if arm=='ballot' else w
    g=read(loc,32768,'repair' if arm=='ballot' else arm)
    y=propagate(g,kind,l)
    s=y['fine']
    print(arm,kind,l,y['low_mass'],s['at01']['complete'],s['at01']['mean'],s['at001']['mean'],flush=True)
    return y

def prepare(w):
    d=w/'new';d.mkdir(exist_ok=True)
    shutil.copy(w/'audit.json',d/'audit.json')
    sup={}
    for n,seed in json.loads((w/'audit.json').read_text())['selected'].items():
        for suffix in ('','.rings','0.txt'):
            name='s'+str(seed)+suffix
            shutil.copy(w/name,d/name)
        r=prep(d,int(n),qualify)
        g=read(d,int(n),'repair')
        sup[n]=dict(ledger=r,stats=spatial(g))
    return sup

if __name__=='__main__':
    w=Path(sys.argv[1]);sup=prepare(w)
    dump(w/'new_supports.json',sup)
    jobs=[(w,arm,kind,60) for arm in ('raw','repair','cube','ballot') for kind in ('carrier','em')]
    jobs.extend((w,'ballot',k,0) for k in ('carrier','em'))
    with ProcessPoolExecutor(4) as pool:
        trials=list(pool.map(low,jobs))
    dump(w/'filtered.json',{a+k+str(l):x for (_,a,k,l),x in zip(jobs,trials)})
    tests=[]
    for s in (4096,32768):
        L=round(s**(1/3))
        waves=[(0,sup[str(s)]['stats']['gap'])]+[(j,math.pi*j/L) for j in range(1,L+1)]+[(-1,1.)]
        tests.extend((w/'new',s,'repair',p,waves) for p in (1,2))
    with ProcessPoolExecutor(4) as pool:
        values=list(pool.map(sweep,tests))
    output={}
    for i,n in enumerate([4096,32768]):
        rows=values[2*i]+values[2*i+1]
        output[n]=dict(**bands(rows,round(n**(1/3))),rows=rows)
    save_scan(w/'new',output)
    shutil.copy(w/'new'/'scan.json',w/'ballot_scan.json')
