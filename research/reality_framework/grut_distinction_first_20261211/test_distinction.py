"""Replay the finite controls without assigning a foundational verdict to them."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

import distinction as d

ROOT=Path(__file__).resolve().parent


def test_fibre_capacity_converse_and_witness():
    rows=d.fibre_capacity_control()
    assert len(rows)==16
    assert all(row['minimal_memory_alphabet']==max(row['fibre_sizes']) for row in rows)
    assert all(len(set(zip(row['coarse_map'],row['injective_record_witness'])))==4 for row in rows)


def test_two_perspectives_classical():
    for a in (2,3):
        for b in (2,3):
            row=d.exact_disjoint_packing(a,b)
            assert row['maximum_hidden_labels']==min(a,b)
    for n in (2,3,4):
        row=d.modular_relation_code(n)
        assert row['encoding_is_reversible_permutation']
        assert row['all_local_projections_equal_and_full']
        assert row['hidden_labels']==n


@pytest.mark.parametrize('n',[2,3,4])
def test_quantum_distinctions_unreadable_locally(n):
    row=d.quantum_relation(n)
    assert row['mutually_orthogonal_joint_states']==n*n
    for k in ('maximum_gram_error','maximum_left_marginal_error','maximum_right_marginal_error'):
        assert row[k]<1e-12


def test_exact_linear_extension_and_hook_counts():
    assert d.linear_extensions(1,8)[0]==1
    assert d.linear_extensions(2,3)[0]==42
    for L in (2,3,4,6,8):
        assert d.linear_extensions(2,L)[0]==d.square_hook(L)
    assert d.linear_extensions(3,2)[0]==48
    assert d.linear_extensions(3,3)[0]==6405442434150
    # The plane-partition count is an independent count of ideals of the cube.
    assert d.linear_extensions(3,3)[1]==980


def test_rank_lower_and_capacity_upper():
    for dim,L in ((1,8),(2,6),(3,2),(3,3)):
        c=d.cube_case(dim,L,True)
        H=int(c['exact_linear_extensions']);n=c['N']
        exact=c['exact_capacity']
        assert H<=pow(L**(dim-1),n-1)
        assert c['rank_layer_lower_count']['log2_count']<=exact['log2_count']
        assert c['analytic_lower_bits']<=c['rank_layer_lower_count']['log2_count']
        r=exact['uniform_modes_per_nonseed_record_required']
        assert pow(r,n-1)>=H
        assert r==1 or pow(r-1,n-1)<H
    assert d.cube_case(3,32)['rank_layer_lower_count']['uniform_modes_per_nonseed_record_required']==186


def test_support_does_not_select_probability():
    row=d.same_support_different_weights()
    assert all(t['same_support'] for t in row['deterministic_test_maps'])
    assert max(t['TV'] for t in row['deterministic_test_maps'])==.49
    assert row['H_p_bits']==1.
    assert .08<row['H_q_bits']<.081


def test_frozen_archived_results_and_exact_large_count():
    data=json.loads((ROOT/'results.json').read_text())
    assert data['protocol_sha256']==hashlib.sha256((ROOT/'PROTOCOL.md').read_bytes()).hexdigest()
    small=next(c for c in data['growth_history_counts'] if c['d']==3 and c['L']==4)
    assert small['exact_linear_extensions']=="213896868423550025518356115338261531036549426"
    assert small['ideals_in_dynamic_program']==232848
    assert small['exact_capacity']['uniform_modes_per_nonseed_record_required']==6
    large=next(c for c in data['growth_history_counts'] if c['d']==3 and c['L']==64)
    assert large['rank_layer_lower_count']['uniform_modes_per_nonseed_record_required']==737
    for c in data['growth_history_counts']:
        bound=c['rank_layer_lower_count']
        assert bound['bits_per_nonseed_record']<=np.log2(c['L']**(c['d']-1))+1e-10
