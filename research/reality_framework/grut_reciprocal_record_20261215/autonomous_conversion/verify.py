"""Checks on the saved results. Reproducing a rejected gate is a successful check."""
from pathlib import Path
import sys,json
w=Path(sys.argv[1]).resolve()
def load(k):return json.loads((w/(k+'.json')).read_text())
s=load('scores');v=s['verdict'];t=load('transfer');f=load('forecast')
# Rebuild the confusion matrices from pilot identities and the frozen calls.
frozen={(z['chart'],z['a'],z['legs']):z for z in f}
assert sum(z['n'] for z in f)==5806 and len(frozen)==24
for k in (128,64):
    for l in (3,5):
        c=dict(tp=0,fp=0,fn=0,tn=0)
        for r in t['rows']:
            if r['k']!=k or r['legs']!=l:continue
            z=frozen[r['chart'],r['a'],l];assert r['expected']==z['expected'] and r['n']==z['n'] and not r['unresolved']
            a,b=set(r['expected']),set(r['actual'])
            for key,x in [('tp',a&b),('fp',a-b),('fn',b-a)]:c[key]+=len(x)
            c['tn']+=r['n']-len(a|b)
        q=next(x for x in t['totals'] if x['k']==k and x['legs']==l and x['chart'] is None)
        assert all(q[x]==c[x] for x in c)
        if l==3:assert c==dict(tp=242,fp=11,fn=20,tn=5363)
        else:assert c==dict(tp=10,fp=7,fn=1,tn=152)
assert v['transfer']['passed'] and v['timing']['passed'] and v['signal']['passed']
assert not v['heat']['passed'] and not v['heat']['gross70_possible'] and v['heat']['transport70']
assert v['finite']['qualifying']==v['finite']['service']==v['finite']['signal']==[]
for c in s['charts']:
    m=c['pilots'];row={(r['arm'],r['exponent'],r['step']):r for r in c['heat']}
    a,b=row['odd',16,32],row['odd',16,64]
    assert b['service'] and b['efficiency21']>.70 and abs(b['ledger_residual'])<.3*abs(a['ledger_residual'])
    assert b['out21']/b['gross']<1e-8 and b['reserve']/b['gross']<.01
    assert .9<row['closed',16,32]['heat']/a['heat']<1 and row['closed',16,32]['trips']==0
    for e in (12,8):assert not row['odd',e,32]['service']
    assert row['odd','cold',32]['heat']==0 and row['odd','cold',32]['service'] and c['cosine_heat']==0
    assert c['reverse']['mismatch']==c['transit']['reverse']['mismatch']==0
    for z in c['windows']:assert z['remote']<.0005 and z['worst_core_live']<.10 and z['peakB']<2/35
    for z in c['finite']:assert z['misses']>900 and not z['pass_service'] and not z['pass_signal']
    for r in c['transit']['heat']:
        if r['arm']=='closed':assert r['heat']==0
        if r['arm']=='run' and r['exponent'] in ('cold',16):
            assert r['turns']==r['misses']==0 and r['five']==(m if r['time']==960 else m-1)
three,five=load('check_contacts')['groups']
assert three['n']==5636 and three['differ']==0 and five['differ']==6 and five['differ_unblocked']==0
b=load('baseline')[0];assert b['forecast']['recall']>.92 and max(b['nearest_edge']['recall'],b['latest_departure']['recall'])<=.5
print('verified')
