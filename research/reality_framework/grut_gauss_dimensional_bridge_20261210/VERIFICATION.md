# Verification checkpoint

11 December 2026 · Replayed after the 10 December research calculations

The 13 new regression checks passed. The combined selected-path suite was rerun and returned 86 passes. The broader repository replay returned 326 passes, ten failures, one skip, and two collection errors. The same ten failed tests and two collection errors occurred on the prior formed-geometry seam head (313 passes); thirteen passes were added. This is not a green full-repository status. The two pre-existing standalone script paths were excluded in the same way as the parent broad run. The generated archive validation-report mutation was restored, not committed.

Runtime: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, pytest 8.4.2, BLAS/OpenMP thread counts one. From the repository root:

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python -m pytest -q research/reality_framework/{grut_gauss_dimensional_bridge_20261210,grut_formed_geometry_seam_20261210,grut_disorder_organization_20261210,grut_internal_response_20261208,grut_pivot_clock_audit_20261207,grut_internal_clock_closure_20261207,grut_spectral_response_20261207,grut_operational_working_theory_20261207,grut_scalar_gauss_bonnet_candidate_20261206}
python -m pytest -q --tb=no --continue-on-collection-errors --ignore=PHYSICS_LEDGER/wall_d2_span_test.py --ignore=calc/t3_05h_frame_test.py
~~~

## Combined targeted output

~~~
........................................................................ [ 83%]
..............                                                           [100%]
86 passed in 42.09s
~~~

## Broad output (exit status 1)

~~~
.F...................................................................... [ 21%]
..F..F.F..F................................s............................ [ 42%]
....................FF..............F......F.....F...................... [ 64%]
........................................................................ [ 85%]
.................................................                        [100%]
=========================== short test summary info ============================
FAILED archive/adjudicator-track_90218f5/provenance/test_calc_result_schema.py::TestCalcResultSchema::test_every_result_carries_identity_key
FAILED provenance/test_expected_red.py::TestExpectedRed::test_a_declaration_citing_a_closed_pass_is_refused
FAILED provenance/test_expected_red.py::TestExpectedRed::test_a_moot_pass_cannot_be_cited_by_a_declaration
FAILED provenance/test_expected_red.py::TestExpectedRed::test_a_symptomless_pass_is_allowed_and_printed
FAILED provenance/test_expected_red.py::TestExpectedRed::test_the_declared_state_is_accepted
FAILED provenance/test_prereg_immutable.py::TestBlindSafe::test_blind_safe_preregs_carry_no_result_adjacent_numerics
FAILED provenance/test_prereg_immutable.py::TestBlindSafe::test_no_sealed_prereg_points_outward_at_its_own_context
FAILED provenance/test_public_doc.py::TestPublicDoc::test_the_calc_manifest_matches_the_repository
FAILED provenance/test_public_numbers.py::TestPublicNumbers::test_no_drift_from_the_register
FAILED provenance/test_public_numbers.py::TestPublicNumbers::test_the_stamped_test_count_is_true
ERROR archive/adjudicator-track_90218f5/gate/test_kms.py
ERROR archive/adjudicator-track_90218f5/provenance/test_corpus_validate.py
10 failed, 326 passed, 1 skipped, 2 errors in 103.01s (0:01:43)
~~~
