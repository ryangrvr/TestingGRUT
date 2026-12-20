"""Flux across the fixed target shell, sampled on the original trajectories."""
from common import *
from concurrent.futures import ProcessPoolExecutor
import subprocess

def one(job):
    w,row=job
    i,h,k=[row[x] for x in ('index','assembly_released','substeps')]
    args=[str(w/'flux'),str(w/f'case{i}'),str(h),str(k)]
    result=np.loadtxt(subprocess.check_output(args,text=True).splitlines())
    assert result.shape==(32,4)
    samples=[]
    for (t,links,stock,mechanical),z in zip(result,row['samples'][1:]):
        assert links==z['links'] and t==z['time']
        samples.append(dict(t=t,rest=stock,radial=mechanical,nonrest=z['net_out']-stock,
                            other=z['net_out']-stock-mechanical))
    print(i,h,k,samples[-1],flush=True)
    return dict(index=i,released=h,substeps=k,samples=samples)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    subprocess.run(['g++','-std=c++17','-O3','-fno-math-errno','-ffp-contract=off',str(ROOT/'flux.cpp'),'-o',str(w/'flux')],check=True)
    data=json.loads((w/'heating.json').read_text())
    with ProcessPoolExecutor(8) as p:dump(w/'flux.json',list(p.map(one,[(w,r) for r in data])))
