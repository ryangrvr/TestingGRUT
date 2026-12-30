"""Apply only the gates in TEST_SPEC.md. No use of timing maxima."""
from pathlib import Path
import json
import csv
import math
from statistics import median

HERE = Path(__file__).resolve().parent
TOL = 1e-9


def read(name):
    with (HERE/name).open() as f:
        return [{k:float(x) for k,x in r.items()} for r in csv.DictReader(f)]


def stats(values):
    return dict(low=min(values),median=median(values),high=max(values))


def score():
    checks = json.loads((HERE/'checks.json').read_text())
    avail = read('availability.csv')
    rates = read('rates.csv')
    sizes = [12,16,24,32]
    expected = {(l,w,s) for l in sizes for w in (0.,.5,3.) for s in ([0] if w==0 else range(36001,36009))}
    assert len(avail)==len(expected)==68
    assert {(r['L'],r['width'],r['seed']) for r in avail}==expected
    expected_r = {(l,w,s,d,t) for l,w,s in expected if w<1 and s in (0,36001)
                  for d in (-.01,0.,.01) for t in [1,4,16,math.inf]}
    assert len(rates)==len(expected_r)==96
    assert {(r['L'],r['width'],r['seed'],r['delta'],r['window_L']) for r in rates}==expected_r
    assert all(math.isfinite(v) for row in avail+rates for k,v in row.items() if k!='window_L')
    assert checks['single']['singlets']==5
    errs = {k:max(checks[k]['errors'].values()) for k in ['single','relational']}
    errs['direct'] = max(max(d.values()) for d in checks['full_hamiltonian'].values())
    errs['availability'] = max(max(r['sum_error'],r['standing_current']) for r in avail)
    errs['range'] = max(max(0, r['modulus']-1, r['P2']-1, -r['P2']) for r in rates)
    errs['matched'] = max(abs(r['success']-.75) for r in rates if not r['delta'])
    eps = max(r['tol_spread'] for r in avail+rates)
    errors = []
    for k in range(5):
        m,o = checks['contacts'][f'angle_{k}_pi_over_8']
        b = k*math.pi/8
        errors.extend([abs(m['memory']-.5-math.sin(b)**2/4),abs(o['rear']-.5-math.sin(b)**4/4)])
        if k==4:
            errors.extend([abs(m['front']-.5),abs(o['front']-.5)])
    for name,target in [('flip',.25),('reset',.5)]:
        m,o = checks['contacts'][name]
        errors.append(abs(o['rear']-target))
        if name=='reset':
            errors.extend([abs(m['spare']-.75),abs(o['memory']-.75)])
    errs['contacts']=max(errors)
    clean = max(errs.values())<=TOL and eps<=1e-7
    output = dict(checks='pass' if clean else 'blocked', max_errors=errs, max_tol_shift=eps,
                  availability={}, rate_windows={})
    for w in (0.,.5,3.):
        all_l = {}
        for l in sizes:
            sub = [r for r in avail if r['L']==l and r['width']==w]
            passed = sum(r['P2']>=.1 for r in sub)
            all_l[l] = dict(count=len(sub),passed=passed, P2=stats([r['P2'] for r in sub]))
        output['availability'][str(w)]=dict(sizes=all_l,
            verdict=('pass' if all(s['passed']>=(1 if w==0 else 6) for s in all_l.values()) else 'fail')
            if clean else 'blocked')
    for t in (1.,4.,16.,math.inf):
        rows = [r for r in rates if r['delta'] and r['window_L']==t]
        values = [r['success'] for r in rows]
        output['rate_windows'][str(t)] = dict(n=len(rows),passes=sum(v>=.7 for v in values),
            success=stats(values),modulus=stats([r['modulus'] for r in rows]),
            verdict=('descriptive' if t==1 else ('pass' if min(values)>=.7 else 'fail'))
            if clean else 'blocked')
    return output


if __name__=='__main__':
    output=score()
    (HERE/'score.json').write_text(json.dumps(output,indent=2,allow_nan=False)+chr(10))
    for key in ['checks','max_errors','max_tol_shift']:
        print(key,output[key])
    for k,row in output['availability'].items():
        print('half-width',k,row['verdict'],{l:(s['passed'],round(s['P2']['median'],5)) for l,s in row['sizes'].items()})
    for k,row in output['rate_windows'].items():
        print('window',k,row)
