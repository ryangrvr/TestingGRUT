"""New histories and locally discoverable candidate ports. No growth selection."""
from common import *
from ballot import new_stream,compile_all,P
from symmetry import connect
from support import prep
from concurrent.futures import ProcessPoolExecutor

tick=3000000000000

def job(pair):
    root,i=pair;w=root/str(i);w.mkdir(exist_ok=True)
    n=32768 if i in [146,147,150,151] else 65536
    d=new_stream(w,root/'build',i,n,100000000 if n==32768 else 500000000)
    d.update(index=i,n=n)
    if d['ready']:
        # A monotone closure bounds the ports any later reversible history can reach.
        # Admission is tested again from the instantaneous full links in return.cpp.
        d['closure']=prep(w,n,connect)
        g=read(w,n,'repair')
        b=d['reference']['counts'][1]
        seed=int(d['seed'])
        tape=(np.random.default_rng(seed+903117).random((n,3,8,18))<P).sum(axis=-1)
        rank=(tape>=5).argmax(axis=-1)+1
        assert (tape[g.i[b:],g.axis[b:]].max(axis=1)>=5).all()
        a=3*rank+2
        rng=np.random.default_rng(seed+7213451)
        offset=rng.integers(1,6*a*tick)
        independent=rng.integers(0,6*a*tick)
        if i>=150:
            offset=rng.integers(1,(6*a*tick)//18)
            changes=[rng.integers(-j,j+1,size=(n,3)) for j in (1000,10000)]
        def edge(x):return x[g.i,g.axis]
        # Reserve for all unused positive ports, including permanently inactive ones.
        deg=np.bincount(np.r_[g.i[:b],g.j[:b]],minlength=n)
        spare=3-np.bincount(g.i[:b],minlength=n)
        left=deg*.25-spare*(5/64)
        assert min(left)>0 and left.sum()+spare.sum()*5/64==b*.5
        d.update(total_ports=int(spare.sum()),moving=g.e-b,least_reserve=left.min(),
            hand_energy=spare.sum()/64,pilot_energy=spare.sum()/16,residual=left.sum(),
            rings=len(g.flux)-g.f,clock=connect.info)
        with (w/'initial').open('w') as f:
            print(n,b,g.e,file=f)
            table=np.c_[g.i,g.j,g.axis,edge(a),edge(offset),edge(independent)]
            if i>=150:table=np.c_[table,edge(changes[0]),edge(changes[1])]
            np.savetxt(f,table,fmt='%d')
    dump(w/'result.json',d)
    print(i,d['ready'],d.get('old_pass'),d.get('moving'),d.get('rings'),flush=True)
if __name__=='__main__':
    start=150 if len(sys.argv)>2 and sys.argv[2]=='phase' else 146
    root=Path(sys.argv[1]).resolve()/'return_runs'
    (root/'build').mkdir(exist_ok=True,parents=True);compile_all(root/'build')
    with ProcessPoolExecutor(4) as pool:list(pool.map(job,[(root,i) for i in range(start,start+4)]))
