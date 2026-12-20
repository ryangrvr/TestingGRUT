"""Score all five cases on the same fresh histories and reverse the trajectories."""
from common import *
from symmetry import transfer
import subprocess
from concurrent.futures import ProcessPoolExecutor
names=['aligned','open','independent','shorter','longer','search','scatter1000','scatter10000']
cols='time full ramp unsupported stock_error energy_error events completions exits upper_bounces launches lower_bounces window_changes first_reflection first_exit'.split()

def one(job):
    root,d,arm=job;mode=names[arm]
    w=root/str(d['index']);dest=w/(mode+'.bin')
    raw=subprocess.check_output([str(root/'ret'),str(w/'initial'),str(arm),str(dest)],text=True).splitlines()
    rows=[];all_ids=np.loadtxt(w/'initial',dtype=int,skiprows=1,usecols=(0,1))
    windows=[list(map(float,s.split())) for s in raw[8:]]
    with dest.open('rb') as fp:
        for s in raw[:7]:
            z=dict(zip(cols,map(float,s.split())))
            live=np.fromfile(fp,dtype=np.int32,count=int(z['full']))
            u,v=all_ids[live].T
            z['depth']=stats(u,v,d['n']);rows.append(z)
        assert not fp.read(1)
    full=any(x<=600 and y>=865 for x,y in windows)
    repeat=any(x<=1450 and y>=1715 for x,y in windows)
    eligible=bool(rows[0]['depth']['d21'] and rows[1]['window_changes']==0 and not rows[0]['ramp'])
    # For any other stationary subset we would need to build its own faces and
    # gauge operators. None is silently assigned the full-support wave error.
    if eligible and not full:print('subset requires direct propagation',d['index'],mode,flush=True)
    assert not full or (rows[0]['full']==len(all_ids) and rows[1]['full']==len(all_ids))
    res=dict(index=d['index'],mode=mode,samples=rows,windows=windows,
        mismatches=int(raw[7]),eligible=eligible,full=full,reformed=repeat)
    print(res['index'],mode,res['mismatches'],full,repeat,[x['depth']['d21'] for x in rows],
        windows[:3],flush=True)
    return res

def wave(job):
    root,d=job;w=root/str(d['index'])
    g=read(w,d['n'],'repair')
    return transfer(g)

if __name__=='__main__':
    out=Path(sys.argv[1]).resolve();root=out/'return_runs'
    subprocess.run(['g++','-std=c++17','-O3',str(ROOT/'return.cpp'),'-o',str(root/'ret')],check=True)
    phase=len(sys.argv)>2 and sys.argv[2]=='phase'
    start=150 if phase else 146
    arms=range(5,8) if phase else range(5)
    data=[json.loads((root/str(i)/'result.json').read_text()) for i in range(start,start+4)]
    valid=[d for d in data if d['ready']]
    with ProcessPoolExecutor(5) as pool:
        results=list(pool.map(one,[(root,d,a) for d in valid for a in arms]))
        for d,waveform in zip(valid,pool.map(wave,[(root,d) for d in valid])):
            d['wave']=waveform
            d['runs']=[r for r in results if r['index']==d['index']]
            for r in d['runs']:
                r['passed']=bool(r['eligible'] and r['full'] and not r['mismatches'] and
                    waveform['error']<.1 and d['rings']==0)
                if r['mode']=='search':
                    r['passed']=r['passed'] and r['reformed'] and r['samples'][2]['exits']>0
    dump(out/('phase_run.json' if phase else 'return_run.json'),data)
