"""Generate secondary records, or apply the independent PORT_SPEC.md checks."""
import csv
import json
import sys
import math
import scipy
from ports import onset,verify,delivery,standing
from run import HERE,table
from score import read,stats


def save(name,output):
    (HERE/name).write_text(json.dumps(output,indent=2,allow_nan=False)+chr(10))


def run():
    small = [onset(w,s,d) for w,s in [(0.,0),(.5,37000)] for d in [-.2,-.01,.01,.2]]
    save('onset.json',dict(scipy=scipy.__version__,rows=small,standing=standing()))
    checks = []
    for L in [6,8,10]:
        for w,s in [(0.,0),(.5,37000+L)]:
            for d in [0.,-.2,-.01,.01,.2]:
                for together in [False,True]:
                    checks.extend(verify(L,w,s,d,together))
            for control in ['flip','reset']:
                checks.extend(verify(L,w,s,0.,False,control))
    table('port_checks.csv',checks)
    fresh = []
    for L in [14,20,28]:
        for w,seed in [(0.,0)]+[(.5,k) for k in range(37001,37005)]:
            for eps in [0.,-.01,.01]:
                for together in [False,True]:
                    fresh.extend(delivery(L,w,seed,eps,together))
    table('port_delivery.csv',fresh)
    print(len(small),len(checks),len(fresh))


def score():
    x = json.loads((HERE/'onset.json').read_text())
    control = x['standing']
    with (HERE/'port_checks.csv').open() as f:
        c = [{k:(x if k=='control' else float(x)) for k,x in r.items()} for r in csv.DictReader(f)]
    d = read('port_delivery.csv')
    assert len(c)==216 and len(d)==180 and len(x['rows'])==8
    assert len({(r['L'],r['seed'],r['time_L'],r['eps'],r['joint'],r['control']) for r in c})==216
    assert len({(r['L'],r['seed'],r['window_L'],r['eps'],r['joint']) for r in d})==180
    assert all(math.isfinite(v) for r in c+d for k,v in r.items() if k not in ('control','window_L'))
    errors = dict(standing_residual=control['residual'],standing_current=control['current'],
                  standing_output=abs(control['output']-control['side']),
                  coefficient=max(r['relative'] for r in x['rows']))
    for k in ['norm_error','P_error','side_error','cond_error']:
        errors[k] = max(r[k] for r in c)
    errors['joint']=max([max(abs(r['B_0']),abs(r['B_pi']-r['half_matched_P']))
                         for r in c if r['joint']]+
                        [max(abs(r['side_0']),abs(r['side_pi']-r['matched_pi']))
                         for r in d if r['joint']])
    errors['matched']=max(abs(r['conditional']-.75) for r in d if not r['eps'])
    lower = max(r['lower_amplitude'] for r in x['rows'])
    shift = max(r['tol_spread'] for r in d)
    finite = max(max(abs(r['ratio']*400/r['eps']**2-1),abs(r['doubling']/1024-1)) for r in x['rows'])
    accepted = max(errors.values())<1e-9 and lower<1e-12 and shift<1e-7 and finite<.01
    ans = dict(checks='pass' if accepted else 'blocked',errors=errors,lower=lower,tol_shift=shift,
               max_relative_small_time_error=finite, delivery={},
               skipped_conditional=sum(r['cond_error']<0 for r in c))
    for w in [16,math.inf]:
        for j in (0,1):
            rows = [r for r in d if r['joint']==j and r['window_L']==w and r['eps']!=0]
            assert len(rows)==30
            cond = [r['conditional'] for r in rows]
            key = str(w)+(' joint' if j else ' single')
            gate = max(abs(t-.5) for t in cond)<1e-9 if not j and math.isinf(w) else (
                min(cond)>=.7 if j else min(cond)<.7)
            ans['delivery'][key] = dict(score=stats(cond), n=len(cond),
                at_least_70=sum(y>=.7 for y in cond),all_success=stats([r['all_success'] for r in rows]),
                prediction=('pass' if gate else 'fail') if accepted else 'blocked')
    save('port_score.json',ans)
    print(json.dumps(ans,indent=2))


if __name__=='__main__':
    if sys.argv[1:]==['run']:
        run()
    elif sys.argv[1:]==['score']:
        score()
    else:
        raise SystemExit('Run python follow.py run or python follow.py score')
