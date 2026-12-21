"""Post-score resolution checks restricted to the two largest incremental errors."""
from campaign import *
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    jobs=[(w,(i,arm,h,'free','live',E,.25,False,'-')) for h in [2048,4096]
         for i in [158,159] for arm,E in [('pair',.1),('seed',0.)]]
    with ProcessPoolExecutor(4) as pool:list(pool.map(run,jobs))
