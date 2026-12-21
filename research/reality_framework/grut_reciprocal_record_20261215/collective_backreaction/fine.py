"""Unresolved 1% step comparison on 158 and 159 at 4096. Double once on those same cases."""
from campaign import *
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    jobs=[(w,(i,arm,8192,'free','live',E,.25,False,'-'))
          for i in [158,159] for arm,E in [('pair',.1),('seed',0.)]]
    with ProcessPoolExecutor(4) as pool:list(pool.map(run,jobs))
