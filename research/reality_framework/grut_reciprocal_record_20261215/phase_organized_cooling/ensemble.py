"""Three matched signs and their cold controls. The only heat loading is at time zero."""
from setup_chart import *
from concurrent.futures import ProcessPoolExecutor
def build(w):
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',here/'service.cpp','-o',w/'live'],check=True)
def run(job):
    w,tag,step,heat,back=job
    d=w/(tag+str(step))
    subprocess.run([w/'live',w/'core',d,str(step),tag[0],str(heat),'900',str(int(back))],check=True)
    arr=np.loadtxt(str(d)+'.txt')
    print(tag,step,len(arr),arr[-1,[1,3,4,5,9,13,14,18,22]],flush=True)
def cases(w):
    for step in (48,96):
        for tag in 'ABC':yield w,tag,step,.5,step==48
        for tag in 'ABC':yield w,tag+'cold',step,0,step==48 and tag=='A'
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();build(w)
    with ProcessPoolExecutor(7) as pool:list(pool.map(run,cases(w)))
