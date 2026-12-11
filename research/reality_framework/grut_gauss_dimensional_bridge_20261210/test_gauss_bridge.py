"""Independent checks of generated incidence, charge ledgers and compact loops."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import coo_matrix
from scipy.special import ellipk

import gauss_bridge as gb
import compact_bridge as cb

ROOT=Path(__file__).resolve().parent


def test_dimension_generalization_matches_parent():
    G=gb.grow(512,3,compare_parent=True)
    parent=json.loads((gb.PARENT/'development_results.json').read_text())
    row=next(r for r in parent['trials'] if r['trial']==0 and r['n']==512)
    assert G.info['parent_labelled_replay']
    assert row['instruction_ticks_used']==G.info['ticks']
    assert row['maximum_complete_cubic_radius']==G.info['radius']


@pytest.mark.parametrize('d,n',[(1,16),(2,64),(3,512),(4,4096)])
def test_local_charge_ledger_on_formed_graph(d,n):
    G=gb.grow(n,d)
    res=gb.local_gauss(G,*G.pair())
    assert res['integer_electric_energy']==res['separation']/2
    for key in ('real_divergence_error','real_energy_identity_error',
                'screened_divergence_error','screened_energy_identity_error'):
        assert res[key]<1e-8
    assert abs(res['screened_net_polarization'])<1e-8
    assert res['real_resistance']>=res['screened_resistance']-1e-10
    assert res['real_electric_energy']<=res['integer_electric_energy']+1e-10
    a,_=gb.infinite_resistance(d,res['separation'])
    b,_=gb.infinite_resistance(d,res['separation'],gb.MU)
    assert res['real_resistance']>=a-1e-8
    assert res['screened_resistance']>=b-1e-8


def test_infinite_resistance_normalization_and_screening():
    for d in range(1,6):
        assert abs(gb.infinite_resistance(d,1)[0]-1/d)<1e-9
        assert gb.infinite_resistance(d,64,gb.MU)[0]<=2*gb.green_self(d,gb.MU)+1e-9
    for r in (2,8,64):assert abs(gb.infinite_resistance(1,r)[0]-r)<1e-8
    z=4+gb.MU**2
    assert abs(gb.green_self(2,gb.MU)-2/(np.pi*z)*ellipk((4/z)**2))<1e-11


def test_screened_binding_on_infinite_line_and_plane():
    rows=gb.screened_delta_binding()
    assert len(rows)==6
    for r in rows:
        assert r['binding_energy_witness_lower_bound']>0
        assert abs(r['pole_identity_residual'])<1e-10
    assert rows[3]['binding_energy_witness_lower_bound']<1e-100


def test_coulomb_variation_at_arbitrarily_weak_example_couplings():
    rows=gb.weak_coulomb_trial()
    assert all(r['negative_trial_gate'] for r in rows)
    assert all(r['rayleigh_upper_estimate']<0 for r in rows)


def test_integer_cycle_basis_and_gauss_closed_transitions():
    G=gb.grow(6,2,0)
    B,C,shifts,e0,q,u,r,pair,alpha=cb.cycles_and_sources(G)
    assert np.array_equal(B@e0,q)
    assert np.max(abs(B@C),initial=0)==0
    assert np.max(abs(B@C@shifts.T),initial=0)==0
    assert C.shape[1]==2
    D0,Dq,A=cb.cut_operator(C,shifts,e0,20)
    assert np.min(D0)==0
    assert np.min(Dq)==r/2
    assert (A-A.T).nnz==0
    difference=cb.lowest(Dq,A,256)-cb.lowest(D0,A,256)
    assert abs(difference-u)<1e-6


def test_tree_integer_and_real_energies_identical():
    G=gb.grow(6,1,0)
    B,C,shifts,e0,q,real,r,_,_=cb.cycles_and_sources(G)
    assert C.shape[1]==len(shifts)==0
    D0,Dq,A=cb.cut_operator(C,shifts,e0,8)
    for K in cb.MAGNETIC:assert cb.lowest(Dq,A,K)-cb.lowest(D0,A,K)==r/2
    assert abs(real-r/2)<1e-12


def test_electric_energy_decreases_by_exact_added_edge_identity():
    G=gb.grow(6,2,0)
    B=G.incidence().toarray();L=B@B.T
    inv=np.linalg.pinv(L,hermitian=True)
    q=np.zeros(G.n);q[0]=1;q[-1]=-1
    # Any edge joining nonadjacent existing vertices decreases the minimum.
    edges=set(tuple(sorted((i,j))) for i,j in zip(G.i,G.j))
    u,v=next((i,j) for i in range(G.n) for j in range(i+1,G.n) if (i,j) not in edges)
    e=np.zeros(G.n);e[u]=1;e[v]=-1
    nextL=L+np.outer(e,e)
    R=float(q@inv@q);R2=float(q@np.linalg.pinv(nextL,hermitian=True)@q)
    prediction=R-(q@inv@e)**2/(1+e@inv@e)
    assert abs(R2-prediction)<1e-11 and R2<=R+1e-12


def test_archived_magnetic_coefficients_and_regulator_followup():
    c=json.loads((ROOT/'compact_results.json').read_text())
    rows=cb.archived_matching()
    for a,b in zip(rows,c['archived_magnetic_matching'],strict=True):
        assert a['fixed_cycle_resolvent_control']['resolvent_minimum_order_coefficient']==b['fixed_cycle_resolvent_control']['resolvent_minimum_order_coefficient']
        assert a['dimensionless_K']==b['dimensionless_K']
    assert rows[1]['dimensionless_K']<1e-4 and rows[2]['dimensionless_K']<1e-6
    follow=json.loads((ROOT/'cutoff_results.json').read_text())
    assert not follow['original_cutoff_gate_retained']
    assert follow['all_followup_pass']
    assert max(r['K256_distance_from_continuous'] for r in follow['cases'])<1e-6


def test_frozen_positive_and_adverse_gates():
    digest=hashlib.sha256((ROOT/'PROTOCOL.md').read_bytes()).hexdigest()
    g=json.loads((ROOT/'gauss_results.json').read_text())
    c=json.loads((ROOT/'compact_results.json').read_text())
    f=json.loads((ROOT/'cutoff_results.json').read_text())
    assert g['protocol_sha256']==c['protocol_sha256']==digest
    assert f['protocol_sha256']==hashlib.sha256((ROOT/'REGULATOR_FOLLOWUP.md').read_bytes()).hexdigest()
    assert all(g['gates'].values())
    assert c['gates']=={'all_computed':True,'cutoff_convergence':False,'strong_loop_static_limit':True}
    assert sum(not x['cutoff_pass'] for x in c['cases'])==2
    assert all(row['difference_from_continuous']>=-1e-6 for case in c['cases']
               for cut in case['cutoffs'] for row in cut['rows'])
