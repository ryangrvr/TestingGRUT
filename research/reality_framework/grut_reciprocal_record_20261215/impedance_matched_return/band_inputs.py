"""Four new comparisons, retaining missed admissions."""
from inputs import *
from return_inputs import job,compile_all
from return_run import one
import subprocess
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();z=w/'return_runs';build=z/'build'
    build.mkdir(exist_ok=True,parents=True);compile_all(build)
    subprocess.run(['g++','-O3','-std=c++17',OLD/'return.cpp','-o',z/'ret'],check=True)
    with ProcessPoolExecutor(4) as pool:
        indices=list(range(158,162))
        list(pool.map(job,[(z,i) for i in indices]))
        runs=[json.loads((z/str(i)/'result.json').read_text()) for i in indices]
        ready=[d for d in runs if d['ready']]
        summaries=list(pool.map(prepare,[(w,w,d['index']) for d in ready]))
        windows=list(pool.map(one,[(z,d,5) for d in ready]))
        for d,summary,chart in zip(ready,summaries,windows):
            d.update(paths=summary,mechanics=chart)
        dump(w/'band_inputs.json',runs)
