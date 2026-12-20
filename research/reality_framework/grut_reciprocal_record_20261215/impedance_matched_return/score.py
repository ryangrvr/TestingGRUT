"""The comparison field and clock are the archived ones. No fitting."""
from inputs import *
from transfer import step

def test(job):
    root,w,i=job
    g,b,z=graph(root,i)
    old=json.loads((OLD/'crossing.json').read_text())[i-150]['scores'][-1]
    data=json.loads((w/'medium.json').read_text())[str(i)]
    field,_=gauge(g);norm=np.linalg.norm
    def get(label):return np.fromfile(w/f'{i}-{label}',dtype=np.float64).reshape(12,g.n)
    f=get('frozen');nt=get('native')
    wave=np.fromfile(z/'wave').reshape(12,g.n)
    replay=norm(nt-wave)/norm(wave)
    assert replay<1.e-11 and max(norm(get(k)-f) for k in ['600','1450'])<1.e-12
    y=get('Y')-f;x=get('X')-f;interaction=nt-f-y-x
    mat=np.stack([y.ravel(),x.ravel(),interaction.ravel()])
    gram=mat@mat.T/norm(nt-f)**2
    assert abs(gram.sum()-1)<1.e-12
    # A uniform multiplier changes the clock even if its impedance stays fixed.
    # Instantaneous density rate carries the same multiplicative factor.
    times=np.array(data['uniform']['clock'])
    tx=0;op=D(g.deg/6*(54/(60-g.deg))**2)@g.L
    p=bell(g.pos);u=p*0;ref=[]
    for t in times:
        for _ in range(2):p,u=step(op,p,u,(t-tx)/2)
        ref.append(g.L@p);tx=t
    ref=np.array(ref)
    for label,row in data.items():
        v=get(label)
        assert np.isfinite(v).all()
        row.update(error=norm(v-field)/norm(v),replacement_error=norm(v-f)/norm(f),
                   final_error=norm(v[-1]-field[-1])/norm(v[-1]),
                   times=norm(v-field,axis=1)/norm(v,axis=1))
        # Keep the three spatial summaries at the most perturbed sample and at release.
        worst=int(np.argmax(row['moving']))
        row['peak_reading']=worst+1
        row['maps']={k:dict(peak=val[worst],last=val[-1]) for k,val in row['maps'].items()}
        for key in ('clock','energy','work','moving'):
            if key=='clock' and label=='uniform':continue
            row[key]={'peak_reading':row[key][worst],'last':row[key][-1]}
        if label.endswith('_fine') or label.endswith('_128'):
            name=label.replace('_fine','').replace('_128','_64')
            row['refinement']=norm(v-get(name))/norm(v)
        row['pass10']=bool(row['error']<.10)
        row['pass005']=bool(row['error']<.005)
    assert abs(old['error']-data['native']['error'])<1.e-11
    print(i,'baseline',replay,'return',data['1450']['error'],'errors',
        {label:round(row['error'],6) for label,row in data.items() if not label.endswith('_fine')},flush=True)
    return dict(index=i,relative_replay=replay,gram=gram,final_clock_error=norm(get('uniform')[-1]-ref[-1])/norm(ref[-1]),arms=data)

if __name__=='__main__':
    root,w=map(Path,sys.argv[1:])
    with ProcessPoolExecutor(4) as pool:
        dump(w/'results.json',list(pool.map(test,[(root,w,i) for i in range(150,154)])))
