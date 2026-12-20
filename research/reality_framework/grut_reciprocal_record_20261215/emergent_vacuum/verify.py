"""Regression checks against the registered finite decisions."""
import json,sys
from pathlib import Path
import numpy as np
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
def read(name):return json.loads((root/(name+'.json')).read_text())
def main():
    base=read('supports');scans=read('scan')
    for n in ('4096','32768'):
        assert read('controls')['jumps'][n]['final_active']==0
        assert read('controls')['jumps'][n]['gauss']<2e-15
        assert base[n]['raw']['E']+base[n]['ledger']['added']==base[n]['repair']['E']
        assert read('new_supports')[n]['stats']['missing']==0
        for q in [*scans[n].values(),read('ballot_scan')[n]]:
            assert not q['centers'] and len(q['rows'])==2*(round(int(n)**(1/3))+2)
            for s in q['rows']:
                assert abs(sum(s['bins002'])-1)<2e-6
        for p in ('raw','repair','cube'):
            for kind in ('em','carrier'):
                d=read('fronts')[n+p+kind]
                assert d['initial_tail']==0 and d['fine']['max_drift']<.001
                assert max(abs(np.array(d['coarse']['rms'])-d['fine']['rms']))<.004
    assert not read('transfer')['passed'] and read('transfer')['below']==4
    assert read('ballot')['passed'] and read('ballot')['below']==8
    assert all(read('local')['counts'][k]==8 for k in ('early','null','transfer','late'))
    for table in ('magnetic','ballot_magnetic'):
        for spectra in read(table).values():
            for q in spectra.values():
                assert all(not r['passed'] and r['in_windows']<.65 for r in q['scores'].values())
    assert not read('coverage')['passed']
    depth=read('depth')
    assert [x['index'] for x in depth]==list(range(136,142))
    for key,total in [('wave',35318),('both',9583)]:
        assert sum(x[key]['total'] for x in depth)==total==sum(x[key]['ok'] for x in depth)
        assert all(x[key]['passed'] for x in depth)
    for x in depth:
        m=x['measurement']; assert m['fraction']<.24 and m['max_eighth']<2e-12
        assert sum(y['total'] for y in m['by_depth'].values())==m['total']
    for r in read('screen'):
        assert r['max_excess']<=0 and r['21']['observed']<r['21']['upper']<5e-6
    assert read('constraint')['certified']
    pressure=read('pressure')['raw']
    assert pressure['gap_ratio']>5
    d=pressure['cases']['parent_field']['drop']
    assert d['no_gradient']<0<d['restored']
    print('All vacuum regression checks passed.')
if __name__=='__main__': main()
