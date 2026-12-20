from inputs import *
from return_inputs import job,compile_all
if __name__=='__main__':
    root=Path(sys.argv[1]).resolve();z=root/'return_runs'
    (z/'build').mkdir(exist_ok=True,parents=True);compile_all(z/'build')
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(job,[(z,i) for i in range(154,158)]))
        ids=[i for i in range(154,158) if json.loads((z/str(i)/'result.json').read_text())['ready']]
        dump(root/'fresh_paths.json',list(pool.map(prepare,[(root,root,i) for i in ids])))
