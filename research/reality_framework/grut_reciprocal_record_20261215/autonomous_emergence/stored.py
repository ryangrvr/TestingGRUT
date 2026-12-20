"""The record stays stationary by symmetry. The carrier background evolves freely."""
from equilibrium import *
from fronts import bell
from transfer import step
from concurrent.futures import ProcessPoolExecutor
import subprocess

def gauge(g):
    p=bell(g.pos);V=(g.C.T@g.C).tocsr()
    E=g.C.T@(np.eye(3)[g.normal]*p[g.base,None]);dE=E*0
    def trace(x):
        return .5*np.bincount(g.base,(g.C@x)[np.arange(g.f),g.normal],minlength=g.n)
    sig=[];jerk=[]
    for t in range(1,13):
        for _ in range(2):E,dE=step(V,E,dE,.5)
        sig.append(trace(E));jerk.append(t*trace(-V@dE))
    return np.array(sig),np.array(jerk)

def simulate(job):
    i,w,sub=job;name=w/f'spin{i}-{sub}'
    with name.with_suffix('.txt').open('w') as fp:
        subprocess.run([str(w/'stored'),str(w/f'case{i}'),str(w/f'init{i}'),str(sub),str(name)],stdout=fp,check=True)
    print(name,flush=True)

def evaluate(job):
    path,w,i=job;g,_,_=load(path,i)
    signal,jerk=gauge(g)
    cols='time links stored deposit_min deposit_max q_core rms_core_cold rms_all_cold rms_current drift leak spin_error min_q max_q midpoint'.split()
    results={};sol=[]
    for sub in (2,4):
        name=w/f'spin{i}-{sub}'
        rows=[dict(zip(cols,z)) for z in np.loadtxt(name.with_suffix('.txt'))]
        assert len(rows)==35 and rows[8]['links']==g.e
        vals=np.fromfile(name,dtype='float64').reshape(2,12,g.n)
        ans=[]
        for r,data in zip([rows[9],rows[22]],vals):
            f=r['q_core']/54;tau=2*f*(1-f)/729;d=(1-2*f)**2/(48*f*(1-f))
            actual=data/tau;pred=signal-d*jerk
            def err(x):return np.linalg.norm(x-actual)/np.linalg.norm(actual)
            ans.append(dict(launch=r['time'],speed=np.sqrt(3*tau),coefficient=d,
                bare=err(signal),corrected=err(pred),previous=err(signal-jerk/960),
                times=np.linalg.norm(pred-actual,axis=1)/np.linalg.norm(actual,axis=1),
                passed=bool(err(pred)<.1)))
        sol.append(vals)
        results[str(sub)]=dict(samples=rows,transfer=ans)
    results['refinement']=[np.linalg.norm(a-b)/np.linalg.norm(b) for a,b in zip(*sol)]
    results['index']=i
    print(i,results['refinement'],[z['corrected'] for z in results['4']['transfer']],rows[-1],flush=True)
    return results
if __name__=='__main__':
    path,w=[Path(p).resolve() for p in sys.argv[1:]]
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off',str(ROOT/'stored.cpp'),'-o',str(w/'stored')],check=True)
    for i in (136,138):
        g,_,_=load(path,i);f,*_=filling(g)
        np.savetxt(w/f'init{i}',np.c_[bell(g.pos),54*f])
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(simulate,[(i,w,s) for i in (138,136) for s in [4,2]]))
        dump(w/'stored.json',list(pool.map(evaluate,[(path,w,i) for i in (136,138)])))
