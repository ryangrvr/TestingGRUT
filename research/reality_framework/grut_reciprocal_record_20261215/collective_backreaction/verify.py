"""Regression checks. These include observed failures, rather than treating them as passes."""
from pathlib import Path
import sys, json, math
w=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
def read(name):
    def reject(token): raise ValueError(token)
    return json.loads((w/(name+'.json')).read_text(),parse_constant=reject)
def total(rows,k):return sum(x[k] for x in rows)
def clean(y):
    assert y['pilots']>y['departed']==y['touched_zero']>0
    assert y['departed']==y['departures']
    assert y['unresolved12']==y['unresolved16']==y['early']==y['missed']==0
    assert .005<y['error']<.10 and y['switch']<.01
    assert y['balance']<1.e-6
    if 'change' in y:assert y['change']['field']<.01
    if y['inverse']:assert max(y['inverse'])<1.e-10

p=read('cluster')
assert len(p)==40 and len({(x['tracks'],x['pulse'],x['seed']) for x in p})==40
for n in [128,256,512,1024,2048]:
    f=[x[str(n)] for x in p]
    assert sum(v['early'][0] for v in f)==20
    assert sum(v['late'][0] for v in f)==28
    assert sum(len(v['late'])-1 for v in f if v['late'][0])==84
    assert all(not any(v[k][1:]) for k in ('early','late','miss') for v in f)
    assert max(v['peak_B'][1] for v in f)<.000016
    assert max(max(v['inverse']) for v in f)<1.e-10
assert sum(z['change']>.01 for z in p)==26 and max(z['change2048'] for z in p)<.003
print('Patch decisions and step changes verified.')
r=read('results');g=r[2:]
assert len(read('charts'))==8 and [x['index'] for x in r]==[152,153,158,159,160,161]
assert total([v['smooth'] for v in g],'departed')==100330
assert sum(z['whole']['unresolved12'] for z in g)==1
for q in g:
    for name in ('smooth','weak','split'):clean(q[name])
    assert q['weak']['refinement']['field']<.01
    assert q['feedback_change']<2.e-8 and q['whole']['error']>.19
    assert q['zero']['unresolved12']==0
    assert q['localized'][-1]['sub']==(8192 if q['index']<160 else 1024)
    for a in q['localized']:
        assert a['turns']>=1 and a['other_early']==a['other_misses']==a['other_changes16']==0
        assert a['other_changes12']==a['other_witness_changes']==a['alone_other_early']==0
        assert a['seed_only_other_misses']==a['alone_other_incomplete12']==a['alone_other_incomplete16']==0
        assert a['other_peak_B']<1/14 and a['other_work_bound']<1/16
    assert q['localized'][-1]['far_error']<.1
for a in read('distance'):
    assert len(a)==2 and all(abs(d['amplitude_difference'])<1e-14 for d in a)
    assert all(f['change']<.01 for f in a[-1]['signals'] if f['minimum_distance']>=4)
print('Four clean and seeded charts, including the failed whole-carrier control, verified.')
m=read('maturity')
assert len(m)==10 and sum(u['test']['reuse'] for u in m)==10
assert {u['index'] for u in m if not u['old']['reuse']}=={153,158,161}
c=read('capacity');d=read('capacity_inputs')
assert len(c)==len(d)==8 and total([x['slots'] for x in c],'departed')==200759
assert [v['index'] for v in c if not v['passed']]==[166]
assert sum(x['passed'] and not x['rings'] for x in c)==5
for v,z in zip(c,d):
    y=v['slots'];clean(y)
    assert v['index']==z['index'] and z['solvent'] and z['max_speed']<=1
    assert z['growth']['clock']['stock_error']==0 and z['growth']['clock']['energy_error']<1.e-8
    assert z['before']==z['debit']+z['after'] and z['min_balance']>0
    assert abs(18*y['stock_debit']-z['debit'])<1.e-6 and y['extra_inertia']==0
    if v['index']<166:assert m[v['index']-156]['hash']==z['growth']['reference']['stream_sha256']
assert math.isclose(d[4]['growth']['peak'],5/282)
failure=read("growth_failure")
assert len(failure)==1 and failure[0]["index"]==166 and failure[0]["late_peak"]==0
for v in read('distant'):
    assert v['timing'] and v['passed']
    f=v['rows'][-1]
    assert f['far']['pass_wave'] and not f['whole']['pass_wave']
    assert f['far']['n']==65448 and f['far']['reference']>.94 and f['far']['disturbance']<.00121
    for z in v['rows']:
        for k in ('pair','seed'):
            s=z[k];assert s['early'] and s['others_early']==s['others_miss']==s['witness_changes']==0
            assert s['others_incomplete12']==s['others_incomplete16']==0
print('Growth, host debits, return and the prospective four-hop comparison verified.')
t=read('thermal');old=[x for x in t if x['old']]
assert len(old)==24 and not any(x['BypassPresent'] for x in t)
for x in t:
    assert abs(x['gate']+x['record']+x['net']-1)<1.e-12
    assert abs(x['outward']-x['inward']-x['net'])<1.e-12
    assert abs(x['balance'])<1.e-10
for x in r:
    e=next(q for q in t if q['index']==x['index'] and 'total' in q)
    assert abs(e['record_energy']+e['emitter_energy']-e['total'])<1.e-9
    for name in ('bulk','pocket'):
        a=x[name]
        assert all(abs(y['initial']-e['total'])<1.e-8 for y in a)
        assert a[-1]['unresolved12']>1000 and a[-1]['relative_balance']<.00006
    assert x['bulk'][-1]['change']['field']<.01 and x['pocket'][-1]['change']['field']>.5
    if x['index'] in [152,158]:
        assert max(x['bulk'][1]['inverse'])<3.e-9 and x['pocket'][1]['inverse'][0]>0
assert sum(x['pocket'][-1]['early'] for x in r)==31880
assert sum(x['bulk'][-1]['early'] for x in r)==512
bath=read('bath_pulse')
assert len(bath)==12 and all(x['runs'][-1]['change']>.9 for x in bath)
e=read('emission')
assert len(e)==50 and all(x['rms']>5.e-6 and x['drift']<1.e-10 for x in e)
for i in range(0,48,4):
    a,b,c0,d0=e[i:i+4]
    assert len({(z['index'],z['style']) for z in [a,b,c0,d0]})==1
    assert c0['export']>4*a['export'] and c0['rms']>a['rms']
    assert d0['export']<b['export']
for x in e[-2:]:
    y=next(v for v in e if v['band']==x['band'] and v['style']==x['style']
        and v['aligned']==x['aligned'] and v['index']==x['index'] and v['order']==44)
    assert max(abs(x[k]-y[k]) for k in ('export','rms','gate'))<2.e-12
print('Thermal replay, failed hot comparisons and both signs of the frequency effect verified.')
dark=read('dark');assert len(dark)==6
assert all(166<=z['modes']<=210 and 0<z['emitter_fraction']<.004 for z in dark)
assert all(z['seed_projection']==0 for z in dark[2:])
cycle=dark[3]['runs']
assert cycle[0]['visible']==0 and all(x['on_cycle_early']==4 and x['other_early']==0
    and x['other_misses']==0 and x['visible']>1 for x in cycle[1:])
a=read('magnet')['routing']
assert a['faces']==180740 and a['permanent_charge']>0
assert a['one_form_error']<1.e-16 and a['without_momentum']>1.e-5
assert max(x['gauss'] for x in a['dynamic']+a['static'])<1.e-18
assert max(x['decoded'] for x in a['dynamic']+a['static'])<1.e-16
assert max(x['direct'] for x in a['dynamic'])>.64
assert max(x['uncompensated'] for x in a['static'])>.01
assert a['static'][-1]['change_since_start']<1.e-18
print('Silent modes, electric constraint, magnetic readout and omitted-term controls verified.')
cells=read('bank_modes')
assert total(cells,'stages')==494688 and total(cells,'needs_signed')==494672
for row,q in zip(cells,d):
    assert row['min_spare']>=18 and row['stages']==q['chart']['stages']
    assert max(row['max_error'].values())<1.e-12 and row['cells']*9==q['before']
z=read('compact')
assert [a['index'] for a in z]==[166,169]
for x in z:
    assert x['charge_error']<1.e-10 and x['energy_error']<1.e-6
    assert x['passed'] and x['turns']==x['missed']==x['absent12']==0
assert max(z[0]['inverse'])<1.e-9
print('Bank identities and periodic trajectories verified.')
