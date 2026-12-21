"""Compare a periodic many-angle bank with the pre-existing small-signal controls."""
from campaign import *
def run_rotor(job):
    w,i,j,mode=job
    amp=np.loadtxt(w/f'slotslive{i}_{j}.log',max_rows=1)[2]
    f=w/f'rotor{mode}{i}_{j}';rev=i==166 and j==256 and mode=='live'
    cmd=[w/'rotor',w/f'chart{i}',f,j,mode,amp,int(rev)]
    subprocess.run(list(map(str,cmd)),check=True)
    print(i,j,mode,Path(str(f)+'.stock').read_text().strip(),flush=True)
def score(w,i):
    def get(mode,j):return load(w/f'rotor{mode}{i}_{j}')
    q,x,t,y,h,r=get('live',256);y=y[:12]
    fixed=get('fixed',256)[3][:12]
    linear=load(w/f'slotslive{i}_256')[3][:12]
    target=h[2]*np.fromfile(w/f'chart{i}/ref').reshape(12,-1)
    norm=np.linalg.norm
    peak,charge,count=np.loadtxt(w/f'rotorlive{i}_256.stock')
    z=dict(index=i,source=h[2],rotors_after_grouping=int(count),
           deposited=h[3],peak_deviation=peak,charge_error=charge,energy_error=max(abs(t[:,8])),
           departed=int(sum(q[:,0]>=0)),lower=int(sum(q[:,8]>0)),turns=int(sum(q[:,9]>0)),
           missed=int(sum(q[:,10]>0)),absent12=int(t[12,1]),absent16=int(t[16,1]),
           gauge_error=norm(y-target)/norm(y),switch=norm(y-fixed)/norm(fixed),
           change=norm(y-get('live',128)[3][:12])/norm(y),harmonic=norm(y-linear)/norm(linear),
           inverse=r)
    z['passed']=bool(z['departed']==z['lower']>0 and z['absent12']==0 and z['gauge_error']<.10
                 and max(z['switch'],z['change'],z['harmonic'])<.01 and peak<=.5)
    return z
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off',HERE/'rotor.cpp','-o',w/'rotor'],check=True)
    jobs=[(w,i,j,mode) for j,mode in [(256,'live'),(256,'fixed'),(128,'live')] for i in (166,169)]
    with ProcessPoolExecutor(6) as pool:list(pool.map(run_rotor,jobs))
    dump(w/'compact.json',[score(w,i) for i in [166,169]])
