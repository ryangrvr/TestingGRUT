"""Fast regressions on admission, all controls, the moving derivative and retiming."""
from pathlib import Path
import sys,json,math
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
def read(k):return json.loads((root/(k+'.json')).read_text())
def test():
    a,b=read('return_run'),read('phase_run')
    assert [d['index'] for d in a+b]==list(range(146,154))
    assert [d['index'] for d in a+b if not d['old_pass']]==[148,153]
    events=0
    for d in a+b:
        n=d['n'];assert d['ready'] and not d['rings'] and d['wave']['error']<.1
        raw=d['reference']['counts'][1];assert d['total_ports']==3*n-raw
        assert d['least_reserve']>=1/64 and d['pilot_energy']+d['hand_energy']+d['residual']==raw/2
        assert d['moving']==d['closure']['added']
        assert [r['passed'] for r in d['runs']]==([True,False,False,True,False] if d['index']<150 else [True,True,False])
        for arm in d['runs']:
            samples=arm['samples']
            events+=int(samples[-1]['events'])
            assert arm['mismatches']==0 and len(samples)==7
            for row in samples:
                assert abs(row['stock_error'])<1.e-8 and abs(row['energy_error'])<1.e-8
                assert row['full']==raw+row['completions']-row['exits']
                assert row['full']+row['ramp']<=raw+d['moving']
            assert arm['eligible']==arm['full']
            if arm['mode'] in ('aligned','search'):
                assert arm['reformed'] and len(arm['windows'])>=2
                assert 1125<=samples[-1]['first_exit']<1126
                assert samples[0]['depth']['d21']==samples[4]['depth']['d21']>0
                assert samples[2]['depth']['d21']==0 and samples[2]['unsupported']>0
            if arm['mode']=='scatter1000':
                assert samples[-1]['first_exit']>940 and not arm['reformed']
    assert events==44464874
    cross=read('crossing');fits=read('retime')
    assert len(cross)==len(fits)==4
    for d,r,z in zip(b,cross,fits):
        assert d['index']==r['index']==z['index']
        base,x,y,s=r['scores']
        assert base['passed'] and base['relative_to_frozen']<.0003
        assert not any(row['passed'] for row in [x,y,s])
        assert max(abs(k) for k in s['stock'])<1.e-10
        assert max(abs(k) for k in s['drift'])<.00006
        assert s['step_change']<.002 and s['step_change']<.3*y['step_change']
        assert s['completions'][-1]-s['exits'][-1]==d['moving']
        assert 0<s['exits'][-1] and s['exits'][2]==0<s['exits'][3]
        assert .76<s['error']<.8 and s['final']>.86 and .19<s['work'][-1]<.22
        assert z['original_gauge']==s['final'] and .8<z['conservative_residual']<z['residual']
    print('Verified 32 reversible trajectories, 44,464,874 forward gate encounters, four moving pulses and four clock fits.')
if __name__=='__main__':test()
