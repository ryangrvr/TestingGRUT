"""Predict the measured current divergence, in space and time, without fitting."""
from support import *
from fronts import CS,CHI,bell
from scan import vacuum
from concurrent.futures import ProcessPoolExecutor
import tempfile,hashlib,shutil

def step(A,x,v,h):
    # Constant-generator Taylor propagation for x'' = -A x.
    p=x.copy();q=v.copy();a=x;b=v
    for j in range(1,23):
        a,b=(h/j)*b,(-h/j)*(A@a)
        p+=a;q+=b
    return p,q

def fields(g,h):
    V=vacuum(g);K,T=g.hop(NU);W=(K@T/CS**2).tocsr()
    C=g.C[:g.f].tocsr()
    def obs(p):
        curl=C@p
        return .5*np.bincount(g.base,curl[np.arange(g.f),g.normal],minlength=g.n)
    phase=bell(g.pos);dp=np.zeros_like(phase)
    E=C.T@(np.eye(3)[g.normal]*phase[g.base,None]);dE=E*0
    assert np.max(abs(g.G.T@E))<1e-11
    rows=[];initial=np.linalg.norm(obs(E)-g.L@phase)/np.linalg.norm(g.L@phase)
    for t in range(1,7 if g.n==4096 else 13):
        for _ in range(round(1/h)):
            E,dE=step(V,E,dE,h)
            phase,dp=step(W,phase,dp,h)
        actual=g.L@phase;pred=obs(E)
        d3=obs(-V@dE)
        change=-(CHI/3)*.5*t*d3
        rows.append(np.stack([actual,pred+change,pred,pred-change]))
    return np.array(rows),initial

def errors(z):
    norm=np.linalg.norm(z[:,0])
    return dict(zip(('corrected','bare','reversed'),
               [np.linalg.norm(z[:,i]-z[:,0])/norm for i in range(1,4)]))

def measure(g,check):
    z,initial=fields(g,.5)
    out=dict(initial=initial,**errors(z),by_time=[errors(u[None]) for u in z],
             outer=errors(z[:,:,np.sum(g.pos**2,axis=1)>=25]))
    if check:
        fine,_=fields(g,.25)
        out['relative_numerical_change']=np.linalg.norm(z-fine)/np.linalg.norm(fine)
        assert out['relative_numerical_change']<1e-9
    return out

def held(job):
    root,row=job;s=row['seed'];n=32768
    with tempfile.TemporaryDirectory() as folder:
        w=Path(folder)
        for suffix in ('','.rings','0.txt'):
            name='s'+str(s)+suffix
            shutil.copy(root/name,w/name)
        assert hashlib.sha256((w/f's{s}0.txt').read_bytes()).hexdigest()==row['sha256']
        dump(w/'audit.json',dict(selected={str(n):s}))
        ledger=prep(w,n)
        out=dict(seed=s,ledger=ledger)
        for arm in ('raw','repair'):
            out[arm]=measure(read(w,n,arm),False)
    print('test',s,out['raw']['corrected'],out['repair']['corrected'],out['repair']['bare'],flush=True)
    return out

def reference(job):
    w,n,a=job
    result=measure(read(w,n,a),True)
    print(n,a,result['corrected'],result['bare'],result['relative_numerical_change'],flush=True)
    return result
if __name__=='__main__':
    w=Path(sys.argv[1]);other=Path(sys.argv[2])
    testset=json.loads((PARENT/'holdout.json').read_text())['32768']['values']
    assert len(testset)==6 and all(not r['terminal'] for r in testset)
    jobs=[(w,n,a) for n in (4096,32768) for a in ARMS]
    with ProcessPoolExecutor(4) as pool:
        base={str(j[1])+j[2]:v for j,v in zip(jobs,pool.map(reference,jobs))}
        data=list(pool.map(held,[(other,r) for r in testset]))
    below=sum(r['repair']['corrected']<.1 for r in data)
    better=sum(r['repair']['corrected']<r['raw']['corrected'] for r in data)
    med={k:np.median([r['repair'][k] for r in data]) for k in ('corrected','bare','reversed')}
    ok=bool(below>=5 and better==6 and med['corrected']<min(med['bare'],med['reversed']))
    print('score',below,better,med,ok,flush=True)
    dump(w/'transfer.json',dict(ordered_speed=CS,gradient=CHI/3,
           discovery=base,test=data,below=int(below),better=int(better),medians=med,passed=ok))
