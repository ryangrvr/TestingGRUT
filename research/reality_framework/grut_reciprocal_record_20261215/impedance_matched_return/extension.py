"""Numerical audit on new histories only. Add one reading after scoring."""
from inputs import *
from transfer import step
from scan import vacuum
import subprocess

def check(job):
    w,i=job
    g,_,z=graph(w,i)
    C=g.C[:g.f];V=vacuum(g);p=C.T@(np.eye(3)[g.normal]*bell(g.pos)[g.base,None]);v=p*0;ref=[]
    for _ in range(13):
        for h in range(2):p,v=step(V,p,v,.5)
        ref.append(.5*np.bincount(g.base,(C@p)[np.arange(g.f),g.normal],minlength=g.n))
    ref=np.array(ref);name=w/f'ext{i}'
    cmd=[w/'extension',z,w,i,'standby',512,1/1024,1,1050,name]
    table=np.loadtxt(subprocess.check_output(list(map(str,cmd)),text=True).splitlines())
    q=np.fromfile(name).reshape(13,g.n);p=np.fromfile(w/f'{i}-main256').reshape(12,g.n)
    norm=np.linalg.norm
    f=q[:12]
    row=dict(index=i,error12=norm(f-ref[:12])/norm(f),error13=norm(q-ref)/norm(q),
      change=norm(f-p)/norm(f),drift=max(abs(table[:,5])),number=max(abs(table[:,6])),
      work12=table[11,4],moving12=table[11,2],moving13=table[12,2])
    print(row,flush=True)
    return row
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    subprocess.run(['g++','-O3','-DREADINGS=13','-std=c++17','-ffp-contract=off',HERE/'medium.cpp','-o',w/'extension'],check=True)
    with ProcessPoolExecutor(4) as pool:dump(w/'extension.json',list(pool.map(check,[(w,i) for i in range(154,158)])))
