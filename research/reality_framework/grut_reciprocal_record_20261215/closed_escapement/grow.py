"""Grow new charts with the parent's own code. TEST.md says which are used."""
import sys,json,shutil
from pathlib import Path
from contextlib import redirect_stdout
import io
here=Path(__file__).resolve().parent;w=Path(sys.argv[1]).resolve()
sys.path[:0]=[str(here.parent/'collective_backreaction'),str(here.parent/'phase_organized_cooling')]
from capacity import *
from setup_chart import prepare
def whole(i):
    row=inputs((w,i));ok=bool(row.get('solvent'))
    if ok:
        simulate((w,i,256,'live'))
        with redirect_stdout(io.StringIO()):prepare(w,w/f'core{i}',i)
    dump(w/f'row{i}.json',row);print(i,'ready' if ok else 'not usable',flush=True);return row
if __name__=='__main__':
    z=w/'return_runs';(z/'build').mkdir(exist_ok=True,parents=True)
    for name in ['reference','priced']:shutil.copy(w/'mature'/name,z/'build'/name)
    with ProcessPoolExecutor(3) as pool:rows=list(pool.map(whole,map(int,sys.argv[2:])))
