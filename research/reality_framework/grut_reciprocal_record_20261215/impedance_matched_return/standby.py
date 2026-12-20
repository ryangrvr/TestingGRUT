"""Conditional private-line test. Never replace the scored field or the clock."""
from inputs import *
from trial import run
import subprocess
def series(i):
    for step in (128,256):
        yield 'main'+str(step),'standby',step,1/1024,1,1050
    yield 'stationary','staticline',256,1/1024,1,1050
    yield 'later','standby',256,1/1024,1,1450
    if i<154:
        yield 'bare','barekick',256,1/1024,1,1050
        yield 'off','off',256,1/1024,1,1050
        yield 'heavy','standby',256,1/256,1,1050
        for f in [2,4,8]:yield 'fast'+str(f),'standby',256,1/1024,1/f,1050

def score(job):
    root,w,i,raw=job
    g,b,z=graph(root,i);f=comparison(g)
    def get(k):return np.fromfile(w/(str(i)+'-'+k),dtype='float64').reshape(12,g.n)
    norm=np.linalg.norm;static=get('stationary')
    d=json.loads((z/'result.json').read_text())
    out={}
    for key,q in raw.items():
        a=get(key)
        assert np.isfinite(a).all()
        out[key]=dict(error=norm(a-f)/norm(a),relative_to_static=norm(a-static)/norm(static),
            final_error=norm(a[-1]-f[-1])/norm(a[-1]),times=norm(a-f,axis=1)/norm(a,axis=1),
            work=q['work'],energy=q['energy'],drift=q['work_drift'],number=q['net_density'],moving=q['moving'])
    change=norm(get('main128')-get('main256'))/norm(get('main256'))
    t=out['main256']
    h=t['error']<.1 and change<.01 and max(t['moving'])>0 and t['moving'][-1]==0
    print(i,change,{k:round(q['error'],7) for k,q in out.items()},h,flush=True)
    return dict(index=i,ready=d['ready'],generation=d if i>=154 else None,results=out,refinement=change,
                passes_square_only=bool(h and not d['rings']),pass10=bool(h),pass005=bool(t['error']<.005))

if __name__=='__main__':
    v,w=[Path(x).resolve() for x in sys.argv[1:]]
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off',HERE/'medium.cpp','-o',w/'standby'],check=True)
    with ProcessPoolExecutor(7) as pool:
        for root,idx in [(v,150),(w,154)]:
            out={i:{} for i in range(idx,idx+4)}
            ids=[i for i in out if json.loads((root/'return_runs'/str(i)/'result.json').read_text())['ready']]
            jobs=[(root,w,i,k,'standby') for i in ids for k in series(i)]
            jobs.sort(key=lambda j:j[3][0])
            for i,k,q in pool.map(run,jobs):
                out[i][k]=q
                print('finished',i,k,flush=True)
            data=list(pool.map(score,[(root,w,i,out[i]) for i in ids]))
            for i in out:
                if i not in ids:data.append(dict(index=i,ready=False,pass10=False))
            dump(w/('standby.json' if idx==150 else 'transfer.json'),data)
