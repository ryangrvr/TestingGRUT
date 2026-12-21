"""Two feedback laws and a cold matched comparator."""
from setup_chart import *
from concurrent.futures import ProcessPoolExecutor
def build(w):
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',here/'split.cpp','-o',w/'split'],check=True)
def job(t):
    w,key,j,law,heat,beg,snap,amp,tag=t
    d=w/f'{key}{j}'
    cmd=[w/'split',w/'core',d,j,law,heat,w/f'even{snap}.state' if beg and heat else '-',beg,amp,tag]
    subprocess.run(list(map(str,cmd)),check=True)
    if tag!='grad':print(d.name,np.loadtxt(str(d)+'.txt')[-1],flush=True)
def cases(w):
    for j in (48,96):
        for beg,key in [(0,'first'),(864,'last')]:
            for code,law,h,amp,snap in [('coupled',2,.5,1,64),('free',1,.5,1,64),('cold',2,0,1,64),
                                      ('weak',2,.5,.1,64),('weakcold',2,0,.1,64)]:
                yield w,key+code,j,law,h,beg,snap,amp,'pulse'
            if beg:yield w,key+'transfer',j,2,.5,beg,32,1,'pulse'
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    if 'windows' not in sys.argv:
        build(w)
        for law in range(3):job((w,'grad',48,law,.5,0,0,1,'grad'))
        if 'build' in sys.argv:sys.exit()
    if 'long' in sys.argv:
        job((w,'continuous',int(sys.argv[-1]),2,.5,0,0,1,'long'))
    else:
        with ProcessPoolExecutor(5) as pool:list(pool.map(job,cases(w)))
