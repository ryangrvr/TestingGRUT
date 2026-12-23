"""Run after the score. The scored moving-shear run at side 4 holds only a few independent histories, so repeat it with
eight more seeds. python more_moving.py scratch   (needs the program built by flow.py run)"""
import json,sys
from flow import *
if __name__=='__main__':
    w=Path(sys.argv[1]);b=dict(base,live=1,wall=1,warm=20,blocks=30,side=4,lam=.1,walkers=150)
    with ThreadPoolExecutor(4) as p:list(p.map(go,[(w,f'more_4_0.1_{r}',dict(b,seed=26122500+r)) for r in range(8)]))
    v=[float(np.loadtxt(w/f'more_4_0.1_{r}.txt')[-15:,6].mean()) for r in range(8)];pinned=1/(2*64*I*(curv:=((zero(cubic(4),4,.02,W0,R)-2*zero(cubic(4),4,0,W0,R)+zero(cubic(4),4,-.02,W0,R))/.0004/I)**.5))
    out=dict(mean_square=v,mean=float(np.mean(v)),error=float(np.std(v,ddof=1)/8**.5),free_between_walls=1/3,pinned_expected=float(pinned))
    (here/'more_moving.json').write_text(json.dumps(out,indent=1)+'\n');print(out)
