"""Finite source selected from the internal-mode bound. Score all times."""
from inputs import *
from drive import prediction,vacuum,dct
import subprocess

def quadrature(g,T,order=96,lead=0):
    V=vacuum(g);C=g.C[:g.f].tocsr()
    e=C.T@(np.eye(3)[g.normal]*bell(g.pos)[g.base,None])
    def obs(a):
        return .5*np.bincount(g.base,(C@a)[np.arange(g.f),g.normal],minlength=g.n)
    assert np.max(abs(V).sum(axis=1))<=32
    om=np.sqrt(16+16*np.cos(np.pi*(np.arange(order)+.5)/order))
    def integral(m):
        x,w=np.polynomial.legendre.leggauss(m);values=[]
        for t in range(1+lead,13+lead):
            h=min(t,T)/2;z=h*(1+x);a=w*h/T*(1-np.cos(2*np.pi*z/T))
            values.append(a@np.cos((t-z[:,None])*om))
        return np.array(values)
    q=integral(48);assert np.max(abs(q-integral(32)))<1e-13
    coeff=dct(q,axis=1)/order;coeff[:,0]*=.5
    a=e;b=(V@a)/16-a;maps=[obs(a),obs(b)]
    for j in range(2,order):
        a,b=b,(V@b)/8-2*b-a;maps.append(obs(b))
    return coeff@np.stack(maps)

def one(job):
    w,i=job;data=json.loads((w/'return_runs'/str(i)/'result.json').read_text())
    if not data['ready']:return dict(index=i,ready=False,passed=False)
    g,_,z=graph(w,i);norm=np.linalg.norm
    target=quadrature(g,5)
    row=dict(index=i,ready=True,old_pass=data['old_pass'],rings=data['rings'])
    file=w/f'band{i}.bin'
    def run(mode,debit,step,T,ref):
        cmd=[w/'band',z,w,i,mode,step,int(debit),file,T]
        d=np.loadtxt(subprocess.check_output(list(map(str,cmd)),text=True).splitlines())
        assert d.shape==(12,27)
        x=np.fromfile(file).reshape(12,g.n)
        E=d[-1,-2]
        return x,dict(error=norm(x-ref)/norm(x),errors=norm(x-ref,axis=1)/norm(x,axis=1),
            drift=max(abs(d[:,-1]))/E,source=E,work=d[-1,4]/E,number=max(abs(d[:,6])),moving=d[:,2])
    stationary,row['stationary']=run('staticline',False,256,5,target)
    for name,debit,T,ref in [('primary',False,5,target),('debit',True,5,target),
                             ('short',False,1,prediction(g))]:
        prev,coarse=run('drive',debit,128,T,ref)
        x,fine=run('drive',debit,256,T,ref)
        change=norm(x-prev)/norm(x)
        good=fine['error']<.10 and change<.01
        row[name]=dict(coarse=coarse,fine=fine,change=change,wave_pass=bool(good))
        if name=='primary':
            row['relative_to_static']=norm(x-stationary)/norm(stationary)
            row['passed']=bool(good and max(fine['moving'])>0 and fine['moving'][-1]==0)
            row['square_only']=bool(row['passed'] and not row['rings'])
        if name=='short' and i<158:
            v=json.loads((w/'speed.json').read_text())[2*(i-150)]['drive']
            assert abs(v['fine']['error']-fine['error'])<1e-13
    file.unlink()
    print(i,*[row[k]['fine']['error'] for k in ['primary','debit','short']],row['relative_to_static'],row['passed'],flush=True)
    return row
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off',HERE/'band.cpp','-o',w/'band'],check=True)
    with ProcessPoolExecutor(6) as pool:
        dump(w/'band.json',list(pool.map(one,[(w,i) for i in range(150,162)])))
