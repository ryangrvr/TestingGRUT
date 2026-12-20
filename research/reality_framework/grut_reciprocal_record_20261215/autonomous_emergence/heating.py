from common import *
import subprocess
from concurrent.futures import ProcessPoolExecutor
cols='time links accepted blocked lost_path deposited E difference total_number radial_energy rms_target net_out jump_12 interior_E min_q max_q jump_error midpoint stored_initial retained'.split()

def one(job):
    w,idx,hot,sub=job
    name=f'heat{idx}-{hot}-{sub}'
    with (w/(name+'.log')).open('w') as f:
        subprocess.run([str(w/'heat'),str(w/f'case{idx}'),str(hot),str(sub),str(w/name)],stdout=f,check=True)
    table=np.loadtxt(w/(name+'.log'))
    assert table.shape==(33,len(cols))
    states=[dict(zip(cols,s)) for s in table]
    n=int(round(states[0]['total_number']/30))
    with (w/name).open('rb') as f:
        r=np.fromfile(f,dtype='float64',count=5*n).reshape(5,n)
        links=np.fromfile(f,dtype='int32').reshape(-1,2)
    assert len(links)==states[-1]['links']
    z=depth(*links.T,n)
    deep=z>=21
    rms=np.sqrt((r[:,deep]**2).mean(axis=1)) if deep.any() else None
    den=30*n
    max_drift=max(abs(s['difference']) for s in states)/den
    max_leak=max(abs(s['total_number']-den) for s in states)/den
    threshold=bool(rms is not None and max(rms)<5e-6 and max_drift<1e-3 and max_leak<1e-10)
    ans=dict(index=idx,n=n,assembly_released=hot,substeps=sub,samples=states,
        max_drift=max_drift,number_error=max_leak,min_q=states[-1]['min_q'],
        topology=stats(*links.T,n),rms_final_core=rms,passed=threshold,
        links_digest=hashlib.sha256(links.tobytes()).hexdigest())
    print(name,ans['topology'],max_drift,max_leak,states[-1]['net_out'],rms,flush=True)
    return ans

if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    subprocess.run(['g++','-std=c++17','-O3','-fno-math-errno','-ffp-contract=off',str(ROOT/'thermal.cpp'),'-o',str(w/'heat')],check=True)
    jobs=[(w,n,h,k) for n in (138,136) for h in (1,0) for k in (32,64)]
    with ProcessPoolExecutor(8) as p:res=list(p.map(one,jobs))
    dump(w/'heating.json',res)
