"""Every scored run. Finished outputs are kept, so an interrupted run can be continued."""
from setup import *
from concurrent.futures import ProcessPoolExecutor
import batch,time
def full_space(job):
    w,name,i,arm,s,tmax,steps=job;f=w/'out'/(name+'.npz')
    if f.exists():return name,0
    t=time.time();matched,at,kappa,share=ARMS[arm]
    at=s if at==8192 else at
    o=batch.run(core(w,i),s,kappa,*parts(w,at,matched)[3],hand(w,i,share),tmax,steps);np.savez(f,**o)
    return name,round(time.time()-t)
def machine(job):
    w,name,i,arm,g,tmax,mode=job;f=w/'out'/name
    if (w/'out'/(name+'.pilots')).exists() and (mode!='reverse' or (w/'out'/(name+'.rev')).exists()):return name,0
    t=time.time();matched,at,kappa,share=ARMS[arm];p=parts(w,at,matched)
    subprocess.run(list(map(str,[w/'wheel',f,core(w,i),64,info(w,i)['raw'],w/'tables'/'spin8192_24_64',8192,kappa,share,g,tmax,mode,24,*p[3],*p[5]])),check=True)
    return name,round(time.time()-t)
def one(j):return (machine if j[-1] in('run','reverse') else full_space)(j)
def jobs(w):
    a=[(w,f'{arm}{i}',i,arm,8192,END,128) for i in FRESH for arm in ARMS]
    a+=[(w,f'{arm}{i}_{s}',i,arm,s,END,128) for i in FULL for s in SIZES[1:] for arm in('original','matched','teeth')]
    a+=[(w,f'{arm}{i}_fine',i,arm,8192,END,256) for i in FULL[:1] for arm in('matched','teeth')]
    a+=[(w,f'{arm}{i}_long',i,arm,8192,LONG,128) for i in FULL for arm in('matched','teeth')]
    b=[(w,f'm_{arm}{i}',i,arm,0,END,'run') for i in FULL for arm in('original','matched','teeth','reversed')]
    b+=[(w,f'm_heat{i}_{k}',i,'teeth',2.**-k,END,'run') for i in FULL for k in(12,10,8)]
    b+=[(w,f'm_first{i}',i,'original',0,60,'run') for i in FIRST]
    b+=[(w,f'm_back{i}',i,'teeth',2.**-8,60,'reverse') for i in FULL]
    return b+a
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();(w/'out').mkdir(exist_ok=True)
    if not (w/'wheel').exists():
        subprocess.run(['g++','-O3','-march=native','-std=c++17','-fno-math-errno','-fcx-limited-range','-ffp-contract=off',here/'wheel.cpp','-o',w/'wheel'],check=True)
    with ProcessPoolExecutor(4) as p:
        for z in p.map(one,jobs(w)):print(*z,flush=True)
