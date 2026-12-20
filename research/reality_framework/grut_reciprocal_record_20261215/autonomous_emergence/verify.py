"""Fast checks on the numerical archive, including the failed arms."""
from pathlib import Path
import sys,json,math
import numpy as np
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
def read(name):return json.loads((root/(name+'.json')).read_text())

def test():
    ledger=read('ledger');hot=read('heating');stored=read('stored')
    cold=read('cold');spectra=read('window');control=read('controls')
    fresh=read('symmetry');more=read('probes');flux=read('flux')
    assert [z['index'] for z in ledger]==list(range(136,140))
    assert len(stored)==2 and len(cold)==6 and len(hot)==len(flux)==8 and len(spectra)==2
    for a,c in zip(ledger,control['inventory']):
        e=a['full']['links']-a['raw']['links']
        assert e==c['votes']-c['rejected']==c['repair']['added'] and c['bridges']>=c['leaves']>0
        assert a['raw']['d21']==0<a['full']['d21']
        for alt in ['local','route']:
            p=a[alt];assert p['final']['links']==a['raw']['links']
            assert p['moves']<=p['spanning_tree_surplus']<=p['non_square']<e
            assert p['final']['d21']==p['number_defect']==0
        for pay,lo,hi in [(.5,4,38),(1.,7,39)]:
            r=a['costs'][str(pay)]
            assert [s['Q'] for s in r if s.get('one_gap_solvent')]==list(range(lo,hi+1))
            z=r[29]
            assert z['minimum']==30-6*pay and z['stock_residual']==0 and z['zero_gap_admissions']==0
            assert abs(z['max_per_bond']-2*((30-pay)/54)**2)<1.e-13
    assert len({(a['index'],a['assembly_released'],a['substeps']) for a in hot})==8
    for j,(a,b) in enumerate(zip(hot,flux)):
        assert (a['index'],a['assembly_released'],a['substeps'])==(b['index'],b['released'],b['substeps'])
        assert not a['passed'] and a['number_error']<1.e-10 and a['max_drift']<1.e-6
        s=a['samples'][-1]
        assert s['min_q']>0 and s['max_q']<54 and s['jump_error']<1.e-10
        assert s['accepted']+s['blocked']+s['lost_path']==control['inventory'][a['index']-136]['repair']['added']
        for t,z in zip(b['samples'],a['samples'][1:]):
            assert abs(t['rest']+t['radial']+t['other']-z['net_out'])<1.e-10
        if a['substeps']==64:
            assert a['links_digest']==hot[j-1]['links_digest'] and a['max_drift']<hot[j-1]['max_drift']/10
            assert abs(b['samples'][-1]['radial']-flux[j-1]['samples'][-1]['radial'])<1
    assert [a['topology']['d21'] for a in hot if a['substeps']==64]==[0,2560,0,0]
    for a in stored:
        b=a['4'];r=b['samples'][-1]
        assert r['deposit_min']>0 and r['deposit_max']<1 and r['links']==ledger[a['index']-136]['full']['links']
        assert max(r[k] for k in ['drift','leak','spin_error'])<1.e-10
        assert max(a['refinement'])<.03 and not b['transfer'][1]['passed']
        assert [z['passed'] for z in a['2']['transfer']]==[z['passed'] for z in b['transfer']]
    for a in cold:
        s=a['profile']
        assert s['relative_stock_error']<1.e-11 and s['chemical_error']<1.e-9 and s['excess']>0
        if 'transfer' in a:
            z=a['transfer']
            assert z['chemical']<min(z['bare'],z['previous'],z['opposite'],.01)
    assert 9<control['pressure']['free_critical']<10 and 12<control['pressure']['dilution_threshold']<13
    for a,n in zip(spectra,control['null']):
        assert a['source']['min_depth']>=21 and a['certificate']['min_scale']>0 and a['certificate']['min_product']>0
        assert n['ratio']<1.e-16 and abs(n['radial']-a['timing']['y']['eighth'])<1.e-12
        for c in a['channels'].values():
            assert c['refine']<1.e-10 and c['matched_error']<1.e-7 and c['plane_error']>.3
            for score in [c['score'],c['score96']]:assert not score['passed'] and score['W1']>.1
        assert a['channels']['y1']['ordered']['weights'][0]<5.e-5
    assert [a['index'] for a in fresh]==[a['index'] for a in more]==list(range(142,146))
    for a,b in zip(fresh,more):
        assert a['passed'] and a['extra']==0 and a['geometry']['d21']>0
        assert a['free_stock']+a['kinetic']+a['hop']==30*a['n']
        assert a['clock']['energy_error']<1.e-8 and a['clock']['stock_error']==0 and a['wave']['change']<1.e-8
        assert a['wave']['error']<a['wave']['previous']<.1
        assert [t for t,z in a['chemistry'].items() if z['range']==0]==['ports1_sym1']
        z=b['magnetic'];assert z['bound']>0 and z['product']>0 and z['relative_stock']<1.e-10
        assert 31<z['timing']['forward_ratios'][0]<32 and 254<z['timing']['return_ratios'][0]<256
        assert z['null_ratio']<1.e-15
        for r in b['fronts'].values():
            for p in r.values():
                assert p['4']['complete']==6 and abs(p['2']['mean']/p['4']['mean']-1)<.01
            assert .04<r['carrier']['4']['mean']/r['em']['4']['mean']<.05
    for z in read('returns'):
        assert [v['completed_before_return'] for v in z['cases']]==[False,False,True]
        assert z['min_integer_wall']<=58 and z['unsupported_other_gates']>0 and z['edge_test']['max_depth']==2
    print('Verified finite ledgers, release and storage failures, conditional fields, aperture controls and four prospective histories.')
if __name__=='__main__':test()
