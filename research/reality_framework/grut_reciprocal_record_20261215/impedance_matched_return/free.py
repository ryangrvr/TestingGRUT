"""Same envelope in the native law. Second control omits all direct forcing in the observation interval."""
from band import *
def contrast(job):
    w,d=job;i=d['index']
    g,_,z=graph(w,i);norm=np.linalg.norm
    assert d['mechanics']['windows'][0][0] < 1050-5*np.sqrt(486) < 1050 < d['mechanics']['windows'][0][1]
    file=w/f'free{i}.bin'
    row=dict(index=i)
    for lead in [0,5]:
        target=quadrature(g,5,lead=lead)
        def run(mode,step):
            cmd=[w/'free',z,w,i,mode,step,0,file,5,lead]
            a=np.loadtxt(subprocess.check_output(list(map(str,cmd)),text=True).splitlines())
            x=np.fromfile(file).reshape(12,g.n)
            assert a.shape==(12,27)
            return x,dict(error=norm(x-target)/norm(x),source=a[-1,-2],work=a[-1,4]/a[-1,-2],
                    drift=max(abs(a[:,-1]))/a[-1,-2],moving=a[:,2],number=max(abs(a[:,6])))
        for label,mode in [('original','native'),('line','drive')]:
            if not lead and mode=='drive':continue # already measured
            prev,coarse=run(mode,128)
            x,fine=run(mode,256)
            change=norm(prev-x)/norm(x)
            key=label+('_early' if lead else '')
            row[key]=dict(coarse=coarse,fine=fine,change=change,
                wave_pass=bool(fine['error']<.1 and change<.01))
            if mode=='drive':
                y,static=run('staticline',256)
                row.update(stationary=static,relative_to_static=norm(x-y)/norm(y))
        print(i,lead,{k:a['fine']['error'] for k,a in row.items() if isinstance(a,dict) and 'fine' in a},flush=True)
    file.unlink()
    return row
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    rows=json.loads((w/'band_inputs.json').read_text())
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off',HERE/'band.cpp','-o',w/'free'],check=True)
    with ProcessPoolExecutor(4) as pool:dump(w/'free.json',list(pool.map(contrast,[(w,r) for r in rows])))
