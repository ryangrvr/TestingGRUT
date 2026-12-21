"""Refine the difference and launch during the large set of transfers around 854."""
import overlap as o
from setup_chart import *
from concurrent.futures import ProcessPoolExecutor
def jobs(w):
    for j in (48,96,192,384):
        for d in [w,w/'second']:
            if j!=384:
                yield d,'activeover',j,'pulse',849,.5,64
                yield d,'activecold',j,'pulse',849,0,64
                if j<192:yield d,'activeretry',j,'pulse',849,.5,32
            if j>96:
                yield d,'firstover',j,'pulse',0,.5,64
                yield d,'firstcold',j,'pulse',0,0,64
if __name__=='__main__':
    w=o.base=Path(sys.argv[1]).resolve()
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',here/'split.cpp','-o',w/'over'],check=True)
    with ProcessPoolExecutor(5) as pool:list(pool.map(o.work,jobs(w)))
