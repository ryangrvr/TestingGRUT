"""Exact finite checks of qualitative distinctions, relational capacity and birth-history storage."""
import argparse
from functools import cache
from itertools import product
from math import factorial, prod, log2, ceil, exp, log
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parent


def surjective_supports(a,b):
    row_masks=[sum(1<<(i*b+j) for j in range(b)) for i in range(a)]
    col_masks=[sum(1<<(i*b+j) for i in range(a)) for j in range(b)]
    return [m for m in range(1,1<<(a*b))
            if all(m&r for r in row_masks) and all(m&r for r in col_masks)]


def exact_disjoint_packing(a,b):
    supports=surjective_supports(a,b)

    @cache
    def best(used):
        return max((1+best(used|s) for s in supports if not used&s),default=0)

    return {"a":a,"b":b,"surjective_support_count":len(supports),
            "maximum_hidden_labels":best(0),"analytic_upper_bound":min(a,b),
            "memo_states":best.cache_info().currsize}


def modular_relation_code(n):
    forward={(h,k):(k,(h+k)%n) for h in range(n) for k in range(n)}
    assert len(set(forward.values()))==n*n
    for (h,k),(a,b) in forward.items():assert (b-a)%n==h
    supp=[{forward[h,k] for k in range(n)} for h in range(n)]
    assert all({x for x,y in row}==set(range(n)) and {y for x,y in row}==set(range(n)) for row in supp)
    assert sum(len(s) for s in supp)==len(set.union(*supp))
    return {"local_alphabet":n,"hidden_labels":n,
            "joint_pairs":n*n,"all_local_projections_equal_and_full":True,
            "encoding_is_reversible_permutation":True}


def quantum_relation(n):
    states=[]
    local_a=local_b=0.
    for a in range(n):
        for b in range(n):
            amplitude=np.zeros((n,n),complex)
            for j in range(n):
                amplitude[j,(j+a)%n]=np.exp(2j*np.pi*b*j/n)/np.sqrt(n)
            states.append(amplitude.ravel())
            local_a=max(local_a,float(np.max(abs(amplitude@amplitude.conj().T-np.eye(n)/n))))
            local_b=max(local_b,float(np.max(abs(amplitude.T@amplitude.conj()-np.eye(n)/n))))
    states=np.array(states)
    gram=states@states.conj().T
    return {"local_hilbert_dimension":n,"mutually_orthogonal_joint_states":n*n,
            "maximum_gram_error":float(np.max(abs(gram-np.eye(n*n)))),
            "maximum_left_marginal_error":local_a,"maximum_right_marginal_error":local_b}


def fibre_capacity_control():
    observed=[]
    for f in product(range(2),repeat=4):
        sizes=[f.count(a) for a in range(2)]
        need=max(sizes)
        witness=None
        for m in range(1,5):
            witness=next((r for r in product(range(m),repeat=4)
                          if len(set(zip(f,r)))==4),None)
            if witness is not None:break
        assert m==need
        observed.append({"coarse_map":list(f),"fibre_sizes":sizes,"minimal_memory_alphabet":m,
                         "injective_record_witness":list(witness)})
    return observed


def linear_extensions(d,L):
    coords=list(product(range(L),repeat=d));n=len(coords)
    index={x:i for i,x in enumerate(coords)}
    prec=[]
    for x in coords:
        ps=0
        for axis in range(d):
            if x[axis]:
                y=list(x);y[axis]-=1
                ps|=1<<index[tuple(y)]
        prec.append(ps)
    full=(1<<n)-1

    @cache
    def completions(mask):
        if mask==full:return 1
        summ=0
        waiting=full^mask
        while waiting:
            bit=waiting&-waiting
            waiting^=bit
            v=bit.bit_length()-1
            if prec[v]&mask==prec[v]:
                summ+=completions(mask|bit)
        return summ

    ans=completions(0);states=completions.cache_info().currsize
    completions.cache_clear()
    return ans,states


def square_hook(L):
    return factorial(L*L)//prod(2*L-i-j-1 for i in range(L) for j in range(L))


def rank_counts(d,L):
    rank=[1]
    for _ in range(d):
        nxt=[0]*(len(rank)+L-1)
        for i,v in enumerate(rank):
            for j in range(L):nxt[i+j]+=v
        rank=nxt
    assert sum(rank)==L**d
    return rank


def ceil_nth_root(m,k):
    assert m>=1 and k>=1
    if m==1:return 1
    r=max(1,ceil(exp(log(m)/k)))
    while pow(r,k)<m:r+=1
    while r>1 and pow(r-1,k)>=m:r-=1
    return r


def count_summary(count,n):
    bits=log2(count)
    return {"log2_count":bits,"integer_bit_length":count.bit_length(),
            "count_sha256_big_endian":hashlib.sha256(count.to_bytes(max(1,(count.bit_length()+7)//8),'big')).hexdigest(),
            "bits_per_nonseed_record":bits/(n-1),
            "uniform_modes_per_nonseed_record_required":ceil_nth_root(count,n-1)}


def cube_case(d,L,exact=False):
    n=L**d
    # Every permutation within a level is permitted after all smaller levels.
    levels=rank_counts(d,L)
    count=prod(factorial(a) for a in levels)
    out={"d":d,"L":L,"N":n,"rank_layer_count":len(levels),"maximum_rank_size":max(levels),
         "rank_layer_lower_count":count_summary(count,n),
         "analytic_lower_bits":max(0.,(n*log(n/len(levels))-n)/log(2.))}
    if exact:
        h,states=linear_extensions(d,L)
        assert h>=count
        if d==1:assert h==1
        if d==2:assert h==square_hook(L)
        out["exact_linear_extensions"]=str(h)
        out["exact_capacity"]=count_summary(h,n)
        out["ideals_in_dynamic_program"]=states
    return out


def same_support_different_weights():
    ps=(.5,.5);qs=(.99,.01)
    rows=[]
    for output in product(range(2),repeat=2):
        p=[sum(ps[i] for i in range(2) if output[i]==y) for y in range(2)]
        q=[sum(qs[i] for i in range(2) if output[i]==y) for y in range(2)]
        assert [x>0 for x in p]==[x>0 for x in q]
        rows.append({"test_map":list(output),"p_response":p,"q_response":q,
                     "same_support":True,"TV":.5*sum(abs(a-b) for a,b in zip(p,q))})
    def H(p):return -sum(x*log2(x) for x in p)
    return {"p":ps,"q":qs,"H_p_bits":H(ps),"H_q_bits":H(qs),"deterministic_test_maps":rows}


def run():
    cases={(1,L) for L in (2,4,8)}|{(2,L) for L in (2,3,4,6,8)}|{(3,L) for L in (2,3,4)}
    bigger={(d,L) for d in (2,3) for L in (8,16,32,64)}
    return {"protocol_sha256":hashlib.sha256((ROOT/'PROTOCOL.md').read_bytes()).hexdigest(),
            "reversible_fibres":fibre_capacity_control(),
            "joint_support_packings":[exact_disjoint_packing(a,b) for a in (2,3) for b in (2,3)],
            "classical_modular_relation":[modular_relation_code(n) for n in (2,3,4)],
            "quantum_relations":[quantum_relation(n) for n in (2,3,4)],
            "growth_history_counts":[cube_case(d,L,(d,L) in cases) for d,L in sorted(cases|bigger)],
            "probability_underdetermination":same_support_different_weights()}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path);args=p.parse_args()
    result=json.dumps(run(),indent=2,allow_nan=False)+'\n'
    if args.output:args.output.write_text(result)
    else:print(result,end='')
