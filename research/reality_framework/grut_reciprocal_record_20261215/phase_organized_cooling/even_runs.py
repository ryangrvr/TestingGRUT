"""Reduced 900-unit heat transport, plus full coupled branches about the exact quiet solution."""
from setup_chart import *
from concurrent.futures import ProcessPoolExecutor
def build(w):
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',here/'parity.cpp','-o',w/'even'],check=True)
def run(job):
    w,tag,s,eps,heat,beg,pulse,save=job
    dest=w/(tag+str(s))
    cmd=[w/'even',w/'core',dest,s,eps,158608,heat,save,beg,pulse]
    subprocess.run(list(map(str,cmd)),check=True)
    print(tag,s,np.loadtxt(str(dest)+'.txt')[-1],flush=True)
def reduced(w):
    for s in [16,32,64]:yield w,'even',s,0,.5,0,0,'heat'
def branches(w):
    for s in [48,96]:
        for j,t in [('start',0),('late',864)]:
            for mode in ['cold','warm','blank']:
                state=(w/'even64.state') if t and mode!='cold' else '-'
                yield w,j+mode,s,0,0 if mode=='cold' else .5,t,int(mode!='blank'),state
        yield w,'broken',s,.01,.5,0,0,'-'
        yield w,'brokenprobe',s,.01,.5,0,1,'-'
        yield w,'transfer',s,0,.5,864,1,(w/'even32.state')
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    if len(sys.argv)==2:build(w)
    with ProcessPoolExecutor(4) as pool:
        if 'branch' not in sys.argv:
            jobs=list(reduced(w))
            if 'extra' in sys.argv:jobs=jobs[1:]
            list(pool.map(run,jobs))
        list(pool.map(run,branches(w)))
