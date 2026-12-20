from inputs import *
import subprocess
def run(job):
    root,w,i,spec=job[:4];exe=job[4] if len(job)>4 else "medium";label,mode,sub,mu,width,start=spec
    folder=root/'return_runs'/str(i)
    out=w/(str(i)+'-'+label)
    cmd=[w/exe,folder,w,i,mode,sub,mu,width,start,out]
    t=np.loadtxt(subprocess.check_output(list(map(str,cmd)),text=True).splitlines())
    assert t.shape==(12,25)
    return i,label,dict(mode=mode,sub=sub,mass=mu,width=width,start=start,
        clock=t[:,1],moving=t[:,2],energy=t[:,3],work=t[:,4],work_drift=max(abs(t[:,5])),
        net_density=max(abs(t[:,6])),maps={d:t[:,j:j+6] for d,j in [('full',7),('d12',13),('d21',19)]})

def specs():
    for mode in ('native','Y','X','frozen','park','uniform','wire','wire3','ideal','ideal3'):
        yield mode,mode,64,0,1,1050
    for start in (600,1450):yield str(start),'native',64,0,1,start
    for mode in ('native','wire','ideal','ideal3'):
        yield mode+'_fine',mode,128,0,1,1050
    for mode in ('wire','ideal'):
        for a in (2,4,8):yield mode+'_'+str(a),mode,64,0,1/a,1050
    for mass in (4,16,64,256):
        for sub in (64,128):yield f'line{mass}_{sub}','private',sub,1/mass,1,1050
    for a in (2,4,8):
        yield 'narrow'+str(a),'private',128,1/64,1/a,1050

if __name__=='__main__':
    root,w=[Path(x).resolve() for x in sys.argv[1:]]
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off',HERE/'medium.cpp','-o',w/'medium'],check=True)
    jobs=[(root,w,i,k) for k in specs() for i in range(150,154)]
    data={i:{} for i in range(150,154)}
    with ProcessPoolExecutor(7) as pool:
        for i,label,d in pool.map(run,jobs):
            data[i][label]=d
            if i==153:print('complete',label,flush=True)
    dump(w/'medium.json',data)
