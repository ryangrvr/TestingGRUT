"""Fast regression and independent series-line algebra. Run without -O."""
import json,sys,math
from pathlib import Path
import numpy as np
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
def read(k):return json.loads((root/(k+'.json')).read_text())
def columns(name,i,n):
    a=read(name);assert [d['index'] for d in a]==list(range(i,i+n));return a
def line():
    for l in [3,5,7,9]:
        for w in [.125,.5,1.]:
            B=np.diff(np.eye(l+1),axis=0)
            K=l*w*B.T@B
            K[0,0]+=1-w;K[-1,-1]+=1-w;K[0,-1]-=1-w;K[-1,0]-=1-w
            order=[0,l]+list(range(1,l))
            K=K[np.ix_(order,order)]
            A=K[:2,:2];T=K[:2,2:];D=K[2:,2:]
            J=np.array([[1.,-1],[-1,1]])
            F=-np.linalg.solve(D,T.T)
            assert np.max(abs(A+T@F-J))<2e-14
            assert np.max(abs(F.T@F-((l-1)*np.eye(2)/2-(l*l-1)*J/(6*l))))<2e-14
            # Differentiate the combined direct and private spring energy.
            for time in [.1,1.7,2.8]:
                x=np.sin(np.arange(l+1)*time+.3)
                lag=x[1:-1]-F@x[[0,-1]]
                force=l*np.sum(np.diff(x)**2)-(x[-1]-x[0])**2
                assert abs(force-lag@(D/w)@lag)<1e-12
            mass=l/486
            assert math.sqrt(l*w/mass/486)<=1+1e-14
            om2=4*l*w/mass*math.sin(math.pi/(2*l))**2
            for u in [.05,.4,.85]:
                v=u*om2;delta=J-A+T@np.linalg.solve(D-v*mass*np.eye(l-1),T.T)
                B0=mass*v*(F.T@F)
                assert np.min(np.linalg.eigvalsh(delta-B0))>-1e-11
                assert np.min(np.linalg.eigvalsh(B0/(1-u)-delta))>-1e-11
            z=.001
            exact=A-T@np.linalg.solve(D-z*mass*np.eye(l-1),T.T)
            assert np.max(abs(exact-J+z*mass*F.T@F))<2e-8
def tests():
    assert __debug__
    line()
    paths=columns('paths',150,4)+columns('fresh_paths',154,4)
    counts=[]
    for row in paths:
        h=row['route_hist'];assert sum(h)==row['added'] and h[0]>0
        L=row['lengths'];assert L['3']==sum(i*j for i,j in enumerate(h))
        assert sum(L.values())==row['paths'] and row['paths']-L['3']==h[0]
        counts.append(2*row['added']+sum((int(k)-3)*n for k,n in L.items()))
    assert counts==[30984,30480,61276,61850,61540,61368,61782,61636]
    for row in columns('results',150,4):
        assert row['relative_replay']<2e-14 and row['final_clock_error']<.00042
        m=np.array(row['gram']);assert abs(m.sum()-1)<1e-12 and np.min(np.linalg.eigvalsh(m))>0
        assert m[0,1]>.14 and m[0,2]<-.09 and m[1,2]<-.07
        a=row['arms']
        assert all(a[h]['replacement_error']<1e-13 for h in ['600','1450','ideal'])
        for k,lo,hi in [('native',.76,.8),('Y',.63,.69),('X',.48,.53),('park',.74,.78),
                        ('wire',.81,.86),('uniform',.27,.28),('line256_128',.41,.46)]:
            assert lo<a[k]['error']<hi
        assert a['native']['maps']['d12']['peak'][1]>0 and a['uniform']['maps']['full']['peak'][3]<1e-12
        assert a['native']['maps']['d12']['last'][1:]==[0.]*5 and a['wire_fine']['refinement']<.0011
        assert a['line256_128']['refinement']>.03 and a['ideal3']['pass10']==(row['index']>=152)
    a=columns('standby',150,4)+columns('transfer',154,4)
    assert [z['index'] for z in a if not z['pass10']]==[154,156]
    assert [z['index'] for z in a if z['pass005']]==[152,154,155,156,157]
    assert [z['index'] for z in a if z['passes_square_only']]==[150,151,152,153,155]
    for z in a:
        b=z['results'];q=b['main256']
        assert z['ready'] and z['refinement']<.0012 and max(q['moving'])>0
        assert q['error']<.013 and q['relative_to_static']<.0023
        assert q['drift']<4e-6 and q['number']<2e-14
        assert b['later']['relative_to_static']<1e-14
        if z['index']<154:assert b['bare']['error']>.55 and b['off']['error']>.3
        else:assert z['generation']['old_pass'] and z['generation']['rings']==int(z['index'] in [154,157])
    for t,q in zip(columns('chronology',154,4),columns('extension',154,4)):
        assert t['reformed'] and t['mismatches']==0
        assert all(abs(r['energy_error'])<1e-8 and abs(r['stock_error'])<1e-8 for r in t['samples'])
        assert q['moving12']==int(t['windows'][1][0]>1050+12*math.sqrt(486))
        assert q['moving13']==0 and q['change']<.00022 and q['error12']<.005
        assert (q['error13']>.005)==(q['index']==157)
    for t in columns('drive',150,8):
        assert t['passed'] and .005<t['512']['error']<.014 and t['change']<.00055
        assert t['512']['drift']<1e-6 and t['512']['remaining']==int(t['index'] in [154,156])
    for t in columns('circulation',150,4):
        u=t['maxima'];assert len(t['samples'])==12 and t['permanent_charge']>0
        assert u['gauss']<1e-15 and u['decoded_flux']<1e-15 and u['energy']<2e-15
        assert max(u[k] for k in ['inverse_A','inverse_D','form_error'])<1e-15
        assert u['omitted_form']>1e-5 and u['control_gauss']>.01 and u['direct_flux_relative']>.62
    c=read('cooling');assert len(c)==26
    for j,x in enumerate(c):
        assert x['drift']<5e-13 and x['final_rms']>5e-6 and 0<x['end']<=x['peak']
        assert len(x['rows'])==28 and x['rows'][-1]['growth_work']>0
        if j>=24:
            assert abs(x['end']-c[j-20]['end'])<5e-13
        elif j%2==0:
            assert x['band']=='low' and .033<x['end']<.053 and x['rows'][-1]['gate']>.92
            assert x['end']>200*c[j+1]['end']
        else:assert x['band']=='high' and .00013<x['end']<.00018
    speeds()
    print('Verified the returned signals, series inertia, timing failures, charged encoding and radiation controls.')
def speeds():
    a=read('speed')
    assert [(r['index'],r['debit']) for r in a]==[(i,b) for i in range(150,158) for b in [False,True]]
    for r in a:
        assert r['min_mass']>.829
        assert max(map(abs,r['back'].values()))<4e-15
        assert r['standby']['wave_pass'] and not r['drive']['wave_pass']
        assert .015<r['standby']['fine']['error']<.047 and .21<r['drive']['fine']['error']<.375
        assert r['standby']['fine']['drift']<4e-6 and r['drive']['fine']['drift']<9e-5
    assert math.ceil(4*math.pi/(2*math.sqrt(486/8)*math.sin(math.pi/18)))==5
    extra=columns('band_inputs',158,4)
    assert [r['index'] for r in extra if r['old_pass']]==[159,160]
    for r in extra:
        assert r['n']==65536 and r['ready'] and r['rings']==0 and r['paths']['max_length']<=9
        m=r['mechanics']
        assert m['mismatches']==0 and m['reformed'] and m['windows'][1][0]<1050+12*math.sqrt(486)
    b=columns('band',150,12)
    assert [r['index'] for r in b if not r['passed']]==[154,156]
    assert [r['index'] for r in b if r['old_pass'] and r['square_only']]==[150,151,152,155,159,160]
    for r in b:
        p=r['primary']
        assert p['wave_pass'] and not r['short']['wave_pass']
        assert p['change']<.00016 and p['fine']['drift']<3.2e-6
        assert .018<p['fine']['error']<.062 and .21<r['short']['fine']['error']<.375
        assert .005<r['relative_to_static']<.01 and r['debit']['fine']['error']<p['fine']['error']
        assert p['fine']['number']<1e-13 and p['fine']['work']>p['fine']['drift']
        assert 0<max(p['fine']['moving']) and p['fine']['moving'][-1]==int(r['index'] in [154,156])
    for r,q in zip(b[8:],columns('refine',158,4)):
        assert q['reference_difference']<7e-15 and q['remaining']==0
        assert abs(q['error256']-r['primary']['fine']['error'])<1e-13
        assert q['change']<4e-5 and q['drift']<8e-7 and q['work']>2e-5
    for t,r in zip(b[8:],columns('free',158,4)):
        for k in ('original','original_early','line_early'):
            a=r[k];assert a['change']<.00014 and a['fine']['drift']<3.3e-6
            assert a['wave_pass']==(k=='line_early') and a['fine']['moving']==t['primary']['fine']['moving']
        assert .81<r['original']['fine']['error']<.85
        assert .78<r['original_early']['fine']['error']<.80
        assert .036<r['line_early']['fine']['error']<.085
        assert .006<r['relative_to_static']<.0067
    from fractions import Fraction as Fr
    def inverse(y):return (1/(2*y)-y/4)**2-Fr(1,16)
    cap=-inverse(Fr(37,36))/7
    assert cap==Fr(39785,28387584)<min(Fr(1,112),inverse(Fr(35,36))*8/7)
    r=read('reaction')
    keys={(z['a'],z['length'],z['mode'],z['energy']) for z in r}
    assert len(r)==len(keys)==72
    for z in r:
        assert z['same_turn'] and z['same_decision'] and z['backward']<4e-9
        assert max(z['drift'],z['back_drift'])<8.4e-10 and z['phase_change']<1.04e-8
        assert z['admit']==(z['mode']!='inside' or z['energy']<1/64)
        assert z['hit']==(z['mode']!='inside' or z['energy']<1/16)
        if z['energy']<cap:
            f=lambda v:2*(math.sqrt(9/16+v)-math.sqrt(1/16+v))
            assert f(7*z['energy']/8)-1e-11<=z['periods']<=f(-7*z['energy'])+1e-11
            assert z['admit']
    print('Verified 12 duration comparisons, four source-off trials and 72 closed pilot trajectories.')
if __name__=='__main__':tests()
