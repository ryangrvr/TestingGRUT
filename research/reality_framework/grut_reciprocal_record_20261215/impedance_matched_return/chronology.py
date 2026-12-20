from inputs import *
import subprocess
from return_run import one

if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();root=w/'return_runs'
    subprocess.run(['g++','-O3','-std=c++17',OLD/'return.cpp','-o',root/'ret'],check=True)
    jobs=[(root,json.loads((root/str(i)/'result.json').read_text()),5) for i in range(154,158)]
    with ProcessPoolExecutor(4) as pool:
        dump(w/'chronology.json',list(pool.map(one,[j for j in jobs if j[1]['ready']])))
