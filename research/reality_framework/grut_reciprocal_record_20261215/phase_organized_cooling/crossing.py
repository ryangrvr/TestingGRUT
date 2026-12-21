"""Dense neighborhood of the observed pulse transition. Larger cut on the limiting mode."""
from doublet import *
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    jobs=[(n,L,cut) for n in [87294,87295,87296,87297] for L,cut in [(1,176),(2,176),(2,224)]]
    with ProcessPoolExecutor(2) as pool:dump(w/'crossing.json',list(pool.map(one,jobs)))
