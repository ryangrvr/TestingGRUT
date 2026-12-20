"""A new pulse-independent requalification process on unfiltered growth streams."""
from support import *
from transfer import measure
from prepare import SEED0,P
from rebuild import compile_all,analyze,priced_readout
from concurrent.futures import ProcessPoolExecutor
import hashlib,shutil

def qualify(g):
    p=make_table(g);rng=np.random.default_rng(int(g.seed)+730019)
    counts=[];draws=[];links=[];inspected=0
    for rnd in range(8):
        i,j=np.where(p[:,::2]<0);j=2*j
        dest=np.full(len(i),-1)
        for b in range(6):
            ids=np.where(j//2!=b//2)[0]
            v=p[i[ids],b];ids=ids[v>=0];v=v[v>=0];inspected+=len(ids)
            v=p[v,j[ids]];ids=ids[v>=0];v=v[v>=0];inspected+=len(ids)
            v=p[v,b^1];ids=ids[v>=0];v=v[v>=0];inspected+=len(ids)
            assert np.all((dest[ids]==-1)|(dest[ids]==v))
            dest[ids]=v
        cand=np.where(dest>=0)[0];draws.append(len(cand))
        marks=(rng.random((len(cand),18))<P).sum(axis=1)
        passed=cand[marks>=5];counts.append(len(passed))
        for a,d,c,num in zip(i[passed],j[passed],dest[passed],marks[marks>=5]):
            assert p[a,d]==p[c,d^1]==-1
            p[a,d]=c;p[c,d^1]=a
            links.append((a,d,c,num))
    qualify.attempts=draws
    return links,counts,inspected

def new_stream(w,build,idx,n=32768,limit=100000000):
    seed=SEED0+62837*idx;stem=str(w/f's{seed}')
    fields=subprocess.check_output([str(build/'reference'),str(n),'1',str(seed),str(P),stem],text=True).split()
    path=Path(stem+'0.txt')
    ref=dict(seed=seed,stream_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
             counts=description(path,Path(stem)),prior_hops=sum(map(int,fields[16:19])))
    if ref['counts'][0]!=n:return dict(seed=seed,ready=False,reason='size')
    audit=analyze((path,ref),Path(stem+'.rings'))
    runner=subprocess.run([str(build/'priced'),stem,str(seed),str(P),'10','0','16','0',str(limit)],
                          check=True,capture_output=True,text=True)
    d=priced_readout(runner.stdout.splitlines(),ref)
    terminal=runner.stderr.strip().splitlines()[-1]
    cap=audit['all_short']['max_routed_load']
    ready=d['status']=='complete' and terminal=='terminal'
    dump(w/'audit.json',dict(selected={str(n):seed}))
    prefix={} if idx<136 else dict(time=d['end'],exceeded=bool(d['end']>1.e8))
    return dict(**prefix,seed=seed,ready=ready,reference=ref,peak=d['max_loss_during_growth'],
        acceptance=d['switches_accepted'],terminal=terminal,max_bound=cap,
        old_pass=bool(d['first_early_failure']<0 and d['first_late_failure']<0 and
                   d['switches_accepted'] and d['status']=='complete' and cap<=10))

def arm(g):
    r=np.linalg.norm(g.pos,axis=1)
    return dict(leaves=int((g.deg==1).sum()),near=int(((g.deg<6)&(r<4)).sum()),
                closest=r[g.deg<6].min(),**measure(g,False))

def reballot(w):
    seed=json.loads((w/'audit.json').read_text())['selected']['32768']
    z=w/'vote';z.mkdir(exist_ok=True)
    for suffix in ('','.rings','0.txt'):
        f='s'+str(seed)+suffix
        shutil.copy(w/f,z/f)
    shutil.copy(w/'audit.json',z/'audit.json')
    ledger=prep(z,32768,qualify)
    ledger.update(eligible=qualify.attempts,draws=sum(qualify.attempts)*18,
                  added_hopping_cost=ledger['added']*2*(NU/2)**2)
    return dict(ledger=ledger,**arm(read(z,32768,'repair')))

def one(job):
    base,idx=job
    w=base/str(idx);w.mkdir(exist_ok=True)
    res=new_stream(w,base/'build',idx)
    if not res['ready']:return res
    res['raw']=arm(read(w,32768,'raw'))
    ledger=prep(w,32768);res['two']=dict(ledger=ledger,**arm(read(w,32768,'repair')))
    assert res['two']['leaves']==res['raw']['leaves']
    res['ballot']=reballot(w)
    print('new',idx,res['seed'],res['old_pass'],*[round(res[k]['corrected'],6)
          for k in ('raw','two','ballot')],flush=True)
    return res

if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    case=w/'experiment';case.mkdir(exist_ok=True)
    build=case/'build';build.mkdir(exist_ok=True);compile_all(build)
    with ProcessPoolExecutor(4) as pool:
        trials=list(pool.map(one,[(case,i) for i in range(120,128)]))
    seen=[r for r in trials if r['ready']]
    scores={a:{k:np.median([r[a][k] for r in seen]) for k in ['corrected','bare','reversed']}
            for a in ('raw','two','ballot')} if seen else {}
    count=sum(r['ballot']['corrected']<.10 for r in seen)
    passed=count>=7 and scores['ballot']['corrected']<min(scores['two']['corrected'],
                   scores['ballot']['bare'],scores['ballot']['reversed'])
    print('gate',count,scores,passed,flush=True)
    outlier=reballot(w/'5827640')
    print('revisited',outlier['corrected'],flush=True)
    dump(w/'ballot.json',dict(index_start=120,slot_probability=P,trials=trials,medians=scores,
        below=int(count),passed=bool(passed),outlier=outlier))
