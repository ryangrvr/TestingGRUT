"""Reconstruct the first 1 percent crossing on each disqualified share history."""
from chart_inputs import *
from ballot import P
from completion import priced_readout
w=Path(sys.argv[1]).resolve();out=[]
for z in json.loads((w/'capacity_inputs.json').read_text()):
    d=z['growth']
    if d['old_pass']:continue
    i=z['index'];seed=d['seed']
    stem=str(w/f'return_runs/{i}/s{seed}')
    cmd=[w/'mature'/'priced',stem,str(seed),str(P),'10','0','16','0','500000000']
    p=subprocess.run(cmd,capture_output=True,text=True,check=True)
    r=priced_readout(p.stdout.splitlines(),d['reference'])
    assert d['peak']==r['max_loss_during_growth'] and d['time']==r['end']
    out.append(dict(index=i,trace=p.stderr.strip().splitlines(),early_peak=d['peak'],
                    late_peak=r['max_loss_after_completion']))
dump(w/'growth_failure.json',out)
