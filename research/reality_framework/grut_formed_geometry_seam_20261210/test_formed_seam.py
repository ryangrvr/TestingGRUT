"""Independent checks of the new discrete kernels and canonical geometric seam."""
import hashlib
import json
from math import sqrt, sin, pi
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import triu

import scaling
import seam

ROOT=Path(__file__).resolve().parent


@pytest.fixture(scope='module')
def mesh():
    return seam.grow(4096)


def test_kernel_against_parent():
    _,sizes,H,succ,K,diag,err=scaling.compute_kernel(6)
    _,_,_,_,old,_=scaling.parent_kernel(6,.25)
    diff=K-old
    assert np.max(abs(diff.data),initial=0)<1e-12
    assert (K-triu(K)).nnz==0
    assert err<1e-12
    for i in np.flatnonzero(sizes==5):
        c=len(succ[i])
        assert abs(diag[i]-(1-sin(.25*sqrt(c/6))**2))<1e-14


def test_all_extension_moment_bounds():
    info=scaling.verify_moments(8)
    assert info["checked_nonterminal"]==181
    assert info["maximum_M4_over_C_M2"]<=3
    assert info["maximum_norm_H3_over_C_norm_H1"]<=6
    assert info["largest_lower_bound_over_hazard"]<=1
    assert info["max_TV_at_z_point4"]<=.1


def test_actual_grown_support(mesh):
    assert mesh.growth["parent_replay_match"]
    assert mesh.growth["radius"]==6 and mesh.growth["ball_count"]==377
    assert mesh.growth["ticks"]==1211362
    assert np.all(mesh.deg<=6)


@pytest.mark.parametrize("common",[False,True])
def test_gradient_and_exact_edge_bracket(common):
    mesh=seam.grow(64)
    rng=np.random.default_rng(701946)
    F=rng.normal(size=(mesh.n,3))*.3
    P=rng.normal(size=(mesh.n,3))*.4
    delta=rng.normal(size=(mesh.n,3))
    N=rng.normal(size=mesh.n)
    M=rng.normal(size=mesh.n)
    G=seam.force_gradient(mesh,F,N,common)
    observed=(seam.H(mesh,F+1e-6*delta,P,N,common)-seam.H(mesh,F-1e-6*delta,P,N,common))/2e-6
    expected=mesh.h3*np.sum(G*delta)
    assert abs(observed-expected)<1e-7
    # Independent edge expression for the full Poisson bracket. Includes the
    # capacity derivative mixed terms that are absent from a frozen metric.
    i,j=mesh.i,mesh.j
    W=N[i]*M[j]-N[j]*M[i]
    dif=F[j]-F[i]
    ae,ce=seam.edge_weights(mesh,F,common)
    k=np.column_stack([ae,ae,ce])
    ordinary=np.sum(k*(P[i]+P[j])*dif,axis=1)/2
    d=seam.availability_prime(F[:,2])*P[:,2]
    affected=(dif[:,:3]**2).sum(axis=1) if common else (dif[:,:2]**2).sum(axis=1)
    extra=(d[j]-d[i])*affected/8
    explicit=mesh.h*np.dot(W,ordinary+extra)
    assert abs(explicit-seam.normal_bracket(mesh,F,P,N,M,common))<1e-12


def test_independent_wave_impulses_and_rest_clock(mesh):
    chi,_=seam.smooth_profile(mesh.x)
    a,readout=seam.response_tensor(mesh,chi)
    assert readout["max_probe_difference"]==0
    assert readout["max_direct_center_error"]<1e-12
    assert seam.optical_curvature(mesh,a)>0
    assert seam.optical_curvature(mesh,np.ones(mesh.n))==0
    # Exact constant displacement solves both linear equations at k=0 even
    # with the defect, with gap 0 (u) and 1 (v).
    a0=seam.availability(chi)
    L=mesh.laplacian((a0[mesh.i]+a0[mesh.j])/2)
    assert np.max(abs(L@np.ones(mesh.n)))<1e-11
    # The derivative of the local response from two explicit preparations.
    means=[]
    for shift in (-1e-5,1e-5):
        F=np.zeros((mesh.n,3));F[:,2]=chi
        c=mesh.center
        neighbors=np.r_[mesh.incoming[c],mesh.outgoing[c]]
        F[np.r_[c,neighbors],2]=pi/3+shift
        F[c,0]=1.
        a_perturb=-seam.force_gradient(mesh,F,1.)[neighbors,0]*mesh.h**2
        means.append(np.mean(a_perturb))
    derivative=(means[1]-means[0])/2e-5
    assert abs(derivative-seam.availability_prime(pi/3))<1e-9


def test_nonclosing_shear_and_disjoint_clocks(mesh):
    chi,g=seam.smooth_profile(mesh.x)
    a,_=seam.response_tensor(mesh,chi)
    b=seam.smooth_brackets(mesh,chi,g,a)
    assert abs(b["native"]["disjoint_bracket"])<1e-12
    assert abs(b["common"]["disjoint_bracket"])<1e-12
    s=seam.shear_test(mesh,chi,True)
    assert .9<s["residual_over_integral_Na"]<1.2


def test_closed_force_from_predeclared_load(mesh):
    chi,_=seam.smooth_profile(mesh.x)
    r=seam.backreaction(mesh,chi)
    for runs in r["runs"].values():
        for row in runs:
            assert abs(row["predicted_extra_chi_acceleration"]-sqrt(3)/8)<1e-9
            assert abs(row["predicted_extra_a_acceleration"]+3/32)<1e-9
            assert row["relative_force_error"]<.01
            assert row["max_energy_relative_error"]<1e-3


def test_preserved_registered_gates_and_parent_results():
    p=hashlib.sha256((ROOT/"PROTOCOL.md").read_bytes()).hexdigest()
    b=json.loads((ROOT/"seam_results.json").read_text())
    s=json.loads((ROOT/"scaling_results.json").read_text())
    assert b["protocol_sha256"]==s["protocol_sha256"]==p
    assert seam.gates(b["cases"])==b["gates"]
    assert b["cases"][-1]["growth"]["n"]==262144
    failures={name for name,g in b["gates"].items() if not g}
    assert failures=={"fine_native_full_normal_normal","fine_common_normal_shift"}
    assert all(row["formation_gate"] and row["retention_gate"] for row in s["cases"])
    assert max(s["old_full_curve_max_checkpoint_errors"].values())<1e-10
    assert s["parent_full_kernel_check_n6"]<1e-12
    for c in s["cases"]:
        assert c["largest_survival_shape_size"]==c["n"]-1
        assert c["largest_survival_corner_count"]==3
        assert abs(c["maximum_nonterminal_survival_eigenvalue"]-c["one_left_three_corners_survival"])<1e-12
        assert c["maximum_decrease"]<1e-12
