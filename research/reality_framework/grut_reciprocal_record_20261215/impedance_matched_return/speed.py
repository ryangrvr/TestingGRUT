"""Apply the same speed rule to both launches and both fixed endpoint budgets."""
from inputs import *
from drive import prediction
import subprocess
def score(job):
    w,i,debit=job
    g,b,z=graph(w,i)
    row=dict(index=i,debit=debit)
    norm=np.linalg.norm
    for kind in ('standby','drive'):
        target=comparison(g) if kind=='standby' else prediction(g)
        old=None;out=w/f'cap{i}-{int(debit)}'
        for step in [128,256]:
            reverse=int(kind=='standby' and step==256)
            cmd=[w/'speed',z,w,i,kind,step,int(debit),out,reverse]
            raw=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,check=True)
            d=np.loadtxt(raw.stdout.splitlines());extra=list(map(float,raw.stderr.split()))
            assert len(extra)==(6 if reverse else 1)
            row['min_mass']=extra[0]
            if reverse:
                row['back']=dict(zip(['phase','density','work','energy','mechanical_misses'],extra[1:]))
            x=np.fromfile(out).reshape(12,g.n)
            source=d[-1,-2] if kind=='drive' else 1.
            obs=dict(error=norm(x-target)/norm(x),source=source,work=d[-1,4]/source,
                     drift=max(abs(d[:,-1] if kind=='drive' else d[:,5]))/source,
                     number=max(abs(d[:,6])),remaining=d[-1,2])
            if old is None:first=obs
            else:
                change=norm(x-old)/norm(x)
                assert first['remaining']==obs['remaining']
                row[kind]=dict(coarse=first,fine=obs,change=change,
                    wave_pass=bool(obs['error']<.1 and change<.01))
            old=x
        out.unlink()
    print(i,debit,row['min_mass'],row['standby']['fine']['error'],row['drive']['fine']['error'],row['back'],flush=True)
    return row
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off',HERE/'speed.cpp','-o',w/'speed'],check=True)
    with ProcessPoolExecutor(6) as pool:
        dump(w/'speed.json',list(pool.map(score,[(w,i,debit) for i in range(150,158) for debit in (False,True)])))
