"""Additional numerical checks after observing sensitivity to the saved thermal history."""
from setup_chart import *
from concurrent.futures import ProcessPoolExecutor
import overlap as o
def heat(w):
    o.work((w,'even',128,'heat',0,.5,0))
    o.work((w,'alt',192,'pulse',849,.5,128))
def jobs(w):
    for tag,t,step in [('first',0,768),('active',849,384)]:
        for d in [w,w/'second']:
            yield d,tag+'over',step,'pulse',t,.5,64
            yield d,tag+'cold',step,'pulse',t,0,64
if __name__=='__main__':
    w=o.base=Path(sys.argv[1]).resolve()
    with ProcessPoolExecutor(4) as pool:
        if len(sys.argv)==2:list(pool.map(heat,[w,w/'second']))
        list(pool.map(o.work,jobs(w)))
