"""Compact integer Gauss sector on formed elementary squares."""
import argparse
from itertools import combinations, product
from fractions import Fraction
import hashlib
import importlib.util
import json
from math import gcd
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import solve
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

from gauss_bridge import ROOT,grow

MAGNETIC=(0.,1.,4.,16.,64.,256.)
CUTS=(8,12,16)


def cycles_and_sources(G):
    B=G.incidence().toarray().astype(int)
    i,j=G.i,G.j
    adj=[[] for _ in range(G.n)]
    for e,(v,w) in enumerate(zip(i,j)):
        adj[v].append((int(w),e));adj[w].append((int(v),e))
    visited={0};todo=[0];tree=[]
    for v in todo:
        for w,e in adj[v]:
            if w not in visited:
                visited.add(w);todo.append(w);tree.append(e)
    chords=[e for e in range(len(i)) if e not in tree];rank=len(chords)
    BT=B[1:,tree]
    def tree_flow(q):
        assert q.sum()==0
        f=np.zeros(len(i),dtype=int)
        f[tree]=np.rint(solve(BT,q[1:])).astype(int)
        assert np.array_equal(B@f,q)
        return f
    C=np.zeros((len(i),rank),dtype=int)
    for a,k in enumerate(chords):
        C[:,a]=tree_flow(-B[:,k]);C[k,a]=1
    assert not np.any(B@C)
    edge_id={(int(v),int(w)):k for k,(v,w) in enumerate(zip(i,j))}
    squares=[]
    for v in range(G.n):
        for a,b in combinations(range(G.d),2):
            x,y=G.outgoing[v,a],G.outgoing[v,b]
            if x<0 or y<0:continue
            w=G.outgoing[x,b]
            if w<0:continue
            assert w==G.outgoing[y,a]
            p=np.zeros(len(i),dtype=int)
            for s,t,sign in ((v,x,1),(x,w,1),(y,w,-1),(v,y,-1)):
                p[edge_id[(int(s),int(t))]]=sign
            assert not np.any(B@p)
            z=p[chords];assert np.array_equal(C@z,p)
            squares.append((z.tolist(),int(v),int(w)))
    shifts=np.asarray([x[0] for x in squares],dtype=int).reshape(len(squares),rank)
    if rank:
        assert len(shifts)>=rank
        # For these small graphs, certify the integer span by the gcd of
        # all maximal minors (fundamental cycle coordinates).
        divisors=0
        for subset in combinations(shifts.tolist(),rank):
            divisors=gcd(divisors,abs(round(np.linalg.det(np.asarray(subset)))))
        assert divisors==1
        s,t=squares[0][1:]
    else:
        assert len(shifts)==0
        distances={G.seed:0};todo=[G.seed]
        for v in todo:
            for w,_ in adj[v]:
                if w not in distances:distances[w]=distances[v]+1;todo.append(w)
        s=G.seed;t=min(x for x,d in distances.items() if d==max(distances.values()))
    q=np.zeros(G.n,dtype=int);q[s]=1;q[t]=-1
    e0=tree_flow(q)
    dist=sum(abs(a-b) for a,b in zip(G.coords[s],G.coords[t]))
    phi=np.zeros(G.n);phi[1:]=solve((B@B.T)[1:,1:],q[1:],assume_a='pos')
    real=float(q@phi/2)
    E_long=B.T@phi
    assert np.linalg.norm(B@E_long-q)<1e-10
    if rank:
        # electric energy = longitudinal minimum + quadratic twisted lattice
        alpha=solve(C.T@C,C.T@e0,assume_a='pos')
        assert np.max(abs(e0-E_long-C@alpha))<1e-10
    else: alpha=np.zeros(0)
    return B,C,shifts,e0,q,real,dist,[s,t],alpha


def cut_operator(C,shifts,e0,cut):
    rank=C.shape[1]
    if rank:
        width=2*cut+1
        z=np.indices((width,)*rank,dtype=np.int32).reshape(rank,-1).T-cut
    else:
        z=np.zeros((1,0),dtype=int)
    E=z@C.T
    D0=np.sum(E*E,axis=1)/2
    Dq=np.sum((E+e0)**2,axis=1)/2
    rows=[];cols=[]
    for shift in shifts:
        for sign in (-1,1):
            target=z+sign*shift
            good=np.all(abs(target)<=cut,axis=1)
            rows.extend(np.flatnonzero(good))
            indices=np.ravel_multi_index((target[good]+cut).T,(2*cut+1,)*rank)
            cols.extend(indices)
    A=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(z),len(z))).tocsr()
    assert (A-A.T).nnz==0
    return D0,Dq,A


def lowest(D,A,K):
    if K==0 or A.nnz==0:return float(D.min())
    H=diags(D,format='csr')-K/2*A
    return float(eigsh(H,k=1,which='SA',return_eigenvectors=False,tol=1e-12,
                       v0=np.ones(len(D)))[0])


def compact_case(d,trial):
    G=grow(6,d,trial)
    B,C,shifts,e0,q,real,dist,pair,alpha=cycles_and_sources(G)
    assert np.array_equal(B@e0,q)
    rank=C.shape[1]
    out={'growth':G.info,'charges':pair,'separation':dist,
         'square_count':len(shifts),'basis':C.tolist(),
         'square_coordinate_shifts':shifts.tolist(),'tree_integer_flux':e0.tolist(),
         'twist_alpha':alpha.tolist(),'continuous_minimum_charge_difference':real,
         'bare_integer_minimum':dist/2}
    if rank>3:
        return {**out,'resource_blocker':'cutoff rank above 3'}
    cuts=[]
    for cut in CUTS:
        D0,Dq,A=cut_operator(C,shifts,e0,cut)
        assert abs(Dq.min()-dist/2)<1e-12
        energies=[]
        for K in MAGNETIC:
            zero=lowest(D0,A,K);charged=lowest(Dq,A,K)
            energies.append({'K':K,'vacuum_energy':zero,'charged_energy':charged,
                             'charge_energy_difference':charged-zero,
                             'difference_from_continuous':charged-zero-real})
        cuts.append({'cutoff':cut,'dimension':len(D0),'rows':energies})
    last=cuts[-1]['rows']
    conver=max(abs(x['charge_energy_difference']-y['charge_energy_difference'])
               for x,y in zip(cuts[-2]['rows'],last,strict=True))
    out.update({'cutoffs':cuts,'max_cut12_to16_difference':conver,
                'strong_loop_error':abs(last[-1]['difference_from_continuous']),
                'cutoff_pass':bool(conver<=1e-6),'strong_loop_pass':bool(abs(last[-1]['difference_from_continuous'])<=.01)})
    print('compact',d,trial,rank,len(shifts),real,dist/2,
          [round(x['charge_energy_difference'],9) for x in last],conver,flush=True,file=sys.stderr)
    return out


def archived_matching():
    file=ROOT.parent/'constructive_sprint_20261015'/'induced_gauge'/'run.py'
    spec=importlib.util.spec_from_file_location('archived_loop_paths',file)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    rows=[]
    for m in (1,4,8):
        J=5/(32*m**7)
        replay=mod.minimum_loop_paths(4,mass=Fraction(m),electric=Fraction(1,4))
        rows.append({'m':m,'t':1,'epsilon_E':.25,'J4_static_leading':J,
                     'dimensionless_K':J/.25,'max_degree_8_bound_t2_normL_over_m2':16/(m*m),
                     'fixed_cycle_electric_resolvent_coefficient':replay['coefficient_float'],
                     'fixed_cycle_resolvent_control':replay})
    return rows


def run():
    rows=[compact_case(d,t) for d in (2,3,4) for t in (0,1,2)]
    return {'protocol_sha256':hashlib.sha256((ROOT/'PROTOCOL.md').read_bytes()).hexdigest(),
            'K_values':MAGNETIC,'cycle_cutoffs':CUTS,'cases':rows,
            'archived_magnetic_matching':archived_matching(),
            'gates':{'all_computed':all('cutoffs'in x for x in rows),
                     'cutoff_convergence':all(x.get('cutoff_pass',False) for x in rows),
                     'strong_loop_static_limit':all(x.get('strong_loop_pass',False) for x in rows)}}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    text=json.dumps(run(),indent=2,allow_nan=False)+'\n'
    if args.output:args.output.write_text(text)
    else:print(text,end='')
