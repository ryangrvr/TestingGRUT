"""Retain the original fixed-stock runs. Use a second clock with local contact eligibility."""
from chart_inputs import *
from ballot import new_stream,compile_all,P
from completion import priced_readout
from prepare import SEED0
import hashlib
def one(job):
    v,w,i=job
    build=w/'first';variant=w/'mature'
    if i<162:
        z=v/'return_runs'/str(i);archive=json.loads((z/'result.json').read_text())
    else:
        z=w/f'fresh{i}';z.mkdir(exist_ok=True)
        archive=new_stream(z,build,i,65536,500000000)
    if not archive['ready'] and 'reference' not in archive:
        return dict(index=i,archive=archive,both_ready=False)
    seed=archive['seed'];assert seed==SEED0+62837*i
    ref=archive['reference'];stem=str(z/f's{seed}')
    assert hashlib.sha256(Path(stem+'0.txt').read_bytes()).hexdigest()==ref['stream_sha256']
    result=dict(index=i,seed=seed,hash=ref['stream_sha256'],route=archive['max_bound'],original_pass=archive['old_pass'])
    for name,folder in [('old',build),('test',variant)]:
        p=subprocess.run([str(folder/'priced'),stem,str(seed),str(P),'10','0','16','0','500000000'],
                capture_output=True,text=True,check=True)
        d=priced_readout(p.stdout.splitlines(),ref)
        lines=p.stderr.strip().splitlines()
        r=dict(hits=lines[:3],terminal=lines[-1],early=d['max_loss_during_growth'],
               first=d['first_early_failure'],late=d['first_late_failure'],late_max=d['max_loss_after_completion'],switches=d['switches_accepted'],
               time=d['end'],status=d['status'])
        ok=(r['status']=='complete' and r['first']<0 and r['late']<0 and r['switches']>0 and result['route']<=10)
        r['pass_prior']=bool(ok);r['reuse']=bool(ok and r['terminal']=='terminal')
        if name=='old':
            assert ok==archive['old_pass'] and r['early']==archive['peak'] and r['time']==archive['time']
        result[name]=r
    print(i,result['old']['early'],result['test']['early'],result['test']['switches'],result['test']['reuse'],flush=True)
    return result
if __name__=='__main__':
    v,w=map(lambda x:Path(x).resolve(),sys.argv[1:])
    for b in [w/'first',w/'mature']:
        b.mkdir(exist_ok=True);compile_all(b)
    path=b/'clock.hpp';s=path.read_text();k='        if(base>0){'
    assert s.count(k)==1
    path.write_text(s.replace(k,'        if(q.near.size()<2)base=0.;\n'+k))
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off',b/'priced.cpp','-o',b/'priced'],check=True)
    with ProcessPoolExecutor(4) as pool:
        dump(w/'maturity.json',list(pool.map(one,[(v,w,i) for i in [152,153,*range(158,166)]])))
