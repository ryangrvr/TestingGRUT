"""Regression checks. Reproducing a rejected physical gate is a successful code check."""
from pathlib import Path
import sys,json,numpy as np
w=Path(sys.argv[1]).resolve()
def load(k):return json.loads((w/(k+'.json')).read_text())
r,s=load('scores')
for a,n,m,t in [(r,3552,1505,24000),(s,3706,1536,24531)]:
    assert a['chart']['core_sites']==n and a['chart']['core_pilots']==m
    assert a['origin_depth']>=21 and a['remote_sites']==65473
    for row in a['quiet']:
        assert (row['qualify'],row['total'],row['minimum'],row['turns'],row['miss'])==(m,t,5,0,0)
    for v in a['reduced']:
        assert .75<v['export']<.92 and v['beyond12']>.5 and v['peak_stock']<.5 and v['rms']>.1
    assert a['reduced'][-1]['drift']<.00004
    for k in ['first','active']:
        v=a['refinement'][k][-1]
        assert v['worst']<.1 and v['core_change']<.01 and v['far_change']<.01
        assert v['far']>.001 and not v['pulse_pass'] and v['B']<2/35 and v['far_share']>.9
    assert a['windows']['lastover'][1]['far']==0
for k in 'ABC':
    for row in r['primary'][k]:
        assert row['lower']>.5 and row['turns']>1490 and row['qualify']<5
        assert row['peakB']>1/14 and row['stock']<.5 and row['last']['far_change']>.01
    assert r['primary'][k][0]['reverse'][0]>0
    assert all(z['qualify']==1505 and z['turns']==0 and z['total']==24000 for z in r['primary'][k+'cold'])
assert max(r['primary']['Acold'][0]['reverse'])<1.e-9
for z in r['continuous']:
    assert z['qualify']==1505 and z['total']==24000 and z['miss']==z['turns']==0
    assert z['B']<1/14 and z['outside21']>.8*1776 and z['exchange']>0
assert r['continuous'][1]['B']>10*r['continuous'][0]['B']
for p in ['first','last']:
    assert r['windows'][p+'free'][1]['far']==0
    assert r['windows'][p+'coupled'][1]['far']>.001
    assert r['windows'][p+'weak'][1]['far']>.001
for p in ['start','late']:
    assert r['windows'][p+'warm'][1]['far']>.05
    assert r['windows'][p+'warm'][1]['blank_fraction']==0
assert r['windows']['brokenprobe'][1]['blank_fraction']>.1
for j in load('gauge'):
    for v in j['rows'].values():
        assert v['curl']<1e-17 and v['gauss']<1e-17 and v['uncompensated']>1.e-3 and v['direct_only']>1.e-3
pairs=load('spectrum');assert len(pairs)==48
for x,y in zip(pairs[::4],pairs[1::4]):
    assert not x['aligned'] and not y['aligned'] and x['frequency']=='low' and y['frequency']=='moment'
    assert y['core_ms']>x['core_ms']
    for key in ['core','cross','coarse']:
        v=(y['core_ms']*np.array(y[key])-x['core_ms']*np.array(x[key]))/(y['core_ms']-x['core_ms'])
        assert abs(sum(v)-1)<1.e-10 and v[1]>.8 and v[2]<.1
q=load('doublet');assert len(q)==68
limit=.00015
def worst(N,q):return max(t['err']+t['tail'] for a in q if a['N']==N for t in a['rows'])
assert min(a['N'] for a in q if worst(a['N'],q)<limit)==131072
b=load('boundary');c=load('crossing')
assert [a['ground_cost']>1/16 for a in b[:5]]==[True,True,True,False,False]
for n in [87294,87295,87296,87297]:
    assert (worst(n,c)<limit)==(n>=87296)
    u,v=[z for z in c if z['N']==n and z['stages']==2]
    assert abs(u['rows'][0]['err']-v['rows'][0]['err'])<1.e-11
q=load('cut')
assert q['models'][0]['shares']['at1']<.5<q['models'][1]['shares']['at1']
for z in q['models']:assert abs(z['convergence'][-1]['fifth_ratio']-1)<2.e-6
a,b=load('comparator')['comparators']
assert a['even_ratio']>1.08 and a['odd_ratio']>1.8 and b['magnetic_ratio_minimal']==.25
assert len(load('line'))==40 and max(x['difference'] for x in load('line'))<1e-9
print('Both charts, retained failures, pulse controls, gauge maps, spectral measures, finite occupations, cut and comparator verified.')
