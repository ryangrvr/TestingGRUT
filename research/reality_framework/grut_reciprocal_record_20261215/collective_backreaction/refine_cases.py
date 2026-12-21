"""Keep high-amplitude event sensitivity visible. Never select the best resolution."""
from campaign import *
def extra(w):
    for sub in (512,1024):
        for i in base:
            for arm,E in [('seed',0.),('pair',.1)]:
                yield w,(i,arm,sub,'free','live',E,.25,False,'-')
        if sub==512:
            for i in [152,153]+base:
                for k in ['bulk','pocket']:
                    yield w,(i,k,sub,'free','live',0,0,False,k)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    with ProcessPoolExecutor(6) as pool:list(pool.map(run,extra(w)))
