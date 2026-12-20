"""Finite-band source. All private stages begin at rest. Work is measured separately."""
from inputs import *
from scipy.fft import dct
from scan import vacuum
import subprocess

def prediction(g,order=96):
    # Integrate cos(omega*(t-z)) (1-cos(2*pi*z)) from 0 to 1 analytically.
    V=vacuum(g);C=g.C[:g.f].tocsr()
    e=C.T@(np.eye(3)[g.normal]*bell(g.pos)[g.base,None])
    def obs(a):
        return .5*np.bincount(g.base,(C@a)[np.arange(g.f),g.normal],minlength=g.n)
    m=np.max(abs(V).sum(axis=1));assert m<=32
    om=np.sqrt(16+16*np.cos(np.pi*(np.arange(order)+.5)/order))
    weight=np.sinc(om/(2*np.pi))/(1-(om/(2*np.pi))**2)
    coeff=dct(np.cos((np.arange(1,13)-.5)[:,None]*om)*weight,axis=1)/order
    coeff[:,0]*=.5
    a=e;b=(V@a)/16-a;maps=[obs(a),obs(b)]
    for j in range(2,order):
        a,b=b,(V@b)/8-2*b-a;maps.append(obs(b))
    return coeff@np.stack(maps)

def run(job):
    root,w,i=job
    g,_,z=graph(root,i)
    norm=np.linalg.norm;y=prediction(g)
    old=None;result=dict(index=i)
    for step in (256,512):
        out=w/f'drive{i}'
        cmd=[w/'drive',z,w,i,'drive',step,1/1024,1,1050,out]
        data=np.loadtxt(subprocess.check_output(list(map(str,cmd)),text=True).splitlines())
        assert data.shape==(12,27)
        x=np.fromfile(out).reshape(12,g.n)
        state=dict(error=norm(x-y)/norm(x),times=norm(x-y,axis=1)/norm(x,axis=1),
            source=data[-1,-2],work=data[-1,4],drift=max(abs(data[:,-1]))/data[-1,-2],
            wave_energy=1+data[-1,3],number=max(abs(data[:,6])),remaining=data[-1,2])
        result[str(step)]=state
        if old is not None:result['change']=norm(x-old)/norm(x)
        old=x
    result['passed']=bool(result['change']<.01 and state['error']<.1)
    print(i,state['error'],result['change'],state['drift'],state['source'],flush=True)
    return result
if __name__=='__main__':
    v,w=map(lambda s:Path(s).resolve(),sys.argv[1:])
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off',HERE/'medium.cpp','-o',w/'drive'],check=True)
    with ProcessPoolExecutor(6) as pool:
        dump(w/'drive.json',list(pool.map(run,[(v if i<154 else w,w,i) for i in range(150,158)])))
