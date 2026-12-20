"""Through-return waveform test. No selection by the size or depth of a core."""
from common import *
from stored import gauge
from fronts import bell
from transfer import step
import subprocess
from concurrent.futures import ProcessPoolExecutor

def one(job):
    root,d=job;i=d['index'];w=root/str(i)
    g=read(w,d['n'],'repair')
    np.savetxt(w/'bell',bell(g.pos))
    em,_=gauge(g)
    p=bell(g.pos);v=p*0;W=D(g.deg/6*(54/(60-g.deg))**2)@g.L
    ref=[]
    for _ in range(12):
        for _ in range(2):p,v=step(W,p,v,.5)
        ref.append(g.L@p)
    ref=np.array(ref);norm=np.linalg.norm
    assert abs(norm(ref-em)/norm(ref)-d['wave']['error'])<1.e-10
    scores=[];old=None
    for start,sub in [(600,64),(1050,16),(1050,32),(1050,64)]:
        cmd=[str(root/'cross'),str(w/'initial'),str(w/'bell'),str(start),str(sub),str(w/'wave')]
        series=np.loadtxt(subprocess.check_output(cmd,text=True).splitlines())
        z=np.fromfile(w/'wave',dtype='float64').reshape(12,g.n)
        row=dict(launch=start,substeps=sub,error=norm(z-em)/norm(z),
            relative_to_frozen=norm(z-ref)/norm(ref),final=norm(z[-1]-em[-1])/norm(z[-1]),
            times=norm(z-em,axis=1)/norm(z,axis=1),
            energy=series[:,1],work=series[:,2],drift=series[:,3],stock=series[:,4],
            exits=series[:,5],completions=series[:,6],passed=bool(norm(z-em)<.1*norm(z)))
        if old is not None:row['step_change']=norm(z-old)/norm(z)
        if start==1050:old=z
        scores.append(row)
        print(i,start,sub,row['error'],row['final'],row['relative_to_frozen'],row.get('step_change'),
              row['work'][-1],np.max(abs(row['drift'])),flush=True)
    return dict(index=i,scores=scores)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();root=w/'return_runs'
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off',str(ROOT/'crossing.cpp'),'-o',str(root/'cross')],check=True)
    data=json.loads((w/'phase_run.json').read_text())
    with ProcessPoolExecutor(4) as pool:
        dump(w/'crossing.json',list(pool.map(one,[(root,d) for d in data if d['ready']])))
