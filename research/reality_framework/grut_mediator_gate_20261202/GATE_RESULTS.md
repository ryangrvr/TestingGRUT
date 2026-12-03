# Geometric gate test with an imperfect reset

## Result

For a calibrated additive linear mediator with a central commutator, paths \(f_A(0)=f_B(0)=0\), and a centered Gaussian reference state for the phase readout, let \(B_i\) be the path length and \(r_i\) the residual endpoint length in the covariance seminorm. Then
\[
\boxed{\lvert\Phi\rvert\le
\min\!\left\{\tfrac12(B_A+r_A)(B_B+r_B),\, B_A B_B\right\}.}
\]
The first member recovers the archived \(\tfrac12B_A B_B\) bound at exact reset. The second member is an unconditional open-path bound within the stated additive linear class. Independent calibration of the coupling uncertainties and residual displacements is part of using this inequality. The experiment compares interaction architectures within ordinary quantum mechanics.

[Protocol and diagnostic addition](GATE_SPEC.md) · [Executable comparison](gate.py) · [Raw output](RESULTS.json) · [Closed reference and qubit comparator](https://github.com/ryangrvr/TestingGRUT/blob/98614c171c78103b686e2e3558f8dcb0c2d6664c/research/reality_framework/grut_edition1_controls_20261201/README.md#mediated-interaction-and-available-records)

## 1. Mixed phase for open paths

Use the calibrated additive interaction-picture generators \(\hbar L(a\dot f_A+b\dot f_B)\) with \(a,b\in\{0,1\}\), and \([L(f),L(g)]=i\Omega(f,g) I\). In the Weyl convention \(W(f)=\exp[-i L(f)]\), a sequence with accumulated displacement \(f\) and next displacement \(df\) acquires the phase \(+\Omega(f,df)/2\). The mixed phase of the four branches, lifted by continuous calibration, is consequently
\[
\Phi=\tfrac12\int_0^T
  \bigl[\Omega(f_A,\dot f_B)+\Omega(f_B,\dot f_A)\bigr]dt
 =\int_0^T\Omega(f_A,\dot f_B)\,dt
   -\tfrac12\Omega(f_A(T),f_B(T)).
\]
The choice of overall sign for the symplectic form changes only the phase orientation. With the same unforced branch as reference, the coherence for branch \(ab\) is its Weyl phase times the real positive Gaussian characteristic function \(\exp[-\|a f_A(T)+b f_B(T)\|_\sigma^2/2]\). This motivates measuring the three complex coherences against branch \(00\) and combining their angles. The path or phases must be tracked to avoid a \(2\pi\) ambiguity. The measured visibilities also matter for a reliable phase estimate.

For the first bound append a simultaneous straight radial closure \(f_i(u)=(1-u) f_i(T)\) for \(0\le u\le1\) to both arms. Each branch then moves along a straight line through the origin in its total displacement space and accumulates zero additional phase. The extra lengths are exactly the measured \(r_i\). The closed-loop argument applies to the two extended paths because their commutator is central and \(\lvert\Omega(f,g)\rvert\le2\|f\|_\sigma\|g\|_\sigma\). For the second bound write \(b_i(t)=\int_0^t\|\dot f_i\|_\sigma\,ds\). The integrand in the first expression for \(\Phi\) is bounded in absolute value by \(b_A\dot b_B+b_B\dot b_A\). Integration gives \(B_AB_B\), independently of reset.

## 2. Analytic and numerical controls

| Control | Phase | Bound or comparison |
|---|---:|---|
| Closed oscillator rectangle | 0.910000 | Saturates the closed bound 0.910000. |
| Deliberately asymmetric open schedule | 0.716400 | Residual-adjusted bound 1.098800. |
| Two successive open quadrature pulses | 0.455000 | The closed bound applied to unclosed paths gives 0.227500. The correct open bound 0.455000 is saturated. |
| Closed four-pulse qubit bus | 1.047198 | Same-budget additive linear bound 0.822467. Excess 0.224731 rad. |

The two-open-pulse example can give a false rejection if the reset diagnostic is omitted. Truncated oscillator matrices at cutoffs 24 and 48 reproduced the four complex reference overlaps within \(1.3\times10^{-16}\) for that example. The exact estimates above use the oscillator Weyl algebra and the finite cutoffs provide a numerical comparison. The 128 simultaneous-increment schedules checked under three covariance settings give maximum identity and radial closing residuals below \(9\times10^{-16}\). The Pauli rotation calculation also reproduces the archived closed qubit output and the two uncertainty budgets \(\pi/\sqrt6\). These calculations do not claim experimental data.

In the declared design sensitivity example, allowing 5% upward error on each independently calibrated \(B_i\), residuals up to 2% of each nominal \(B_i\), and 0.03 rad phase error leaves **0.075555 rad** of the ideal qubit comparison margin prior to accounting for other systematics. This allowance is illustrative and depends on independent experimental characterization.

## 3. From a calculation to a measurement

A state-dependent geometric displacement gate provides a platform for the linear control. A primary experimental precedent is [Leibfried et al., Nature 422, 412–415](https://doi.org/10.1038/nature01492). Calibrate the motional covariance, branch-dependent force paths and residual conditional displacement on separate inputs or settings. Track the three reference coherences against the same unforced branch. Test a closed rectangle, a deliberately nonclosing displacement schedule, and a competing calibrated architecture. For any advertised rejection require the lower confidence bound on the phase magnitude to exceed the upper confidence bound on the appropriate adjusted inequality, plus justified phase allowances for omitted terms. Control poor fringe visibility, pulse cross-talk and direct joint evolution independently.

For a conservative allowance, let a calibrated branch-preserving comparison replace \(H_{ab}\) by an additive linear \(H^0_{ab}\) and suppose the differences have bounded integrated norms \(\eta_{ab}=\hbar^{-1}\int_0^T\|H_{ab}-H^0_{ab}\|\,dt\) on the comparison domain. Duhamel gives \(\|U_{ab}-U^0_{ab}\|\le\eta_{ab}\). A reference coherence differs by at most \(\eta_{ab}+\eta_{00}\) as a complex number. If the actual modulus is bounded below by \(v_{ab}>\eta_{ab}+\eta_{00}\), disk geometry bounds its phase error by \(\arcsin[(\eta_{ab}+\eta_{00})/v_{ab}]\). Sum the relevant three errors in the mixed phase. This accounts for changes of the branch evolution as well as a direct contribution to its angle. As an example, if only branch 11 differs by a calibrated bounded joint term and its visibility is at least 0.90, an integrated norm below about 0.0679 in units of \(\hbar\) would fit within the illustrative margin above, before allocating any other systematic allowance. Establishing such a bound for an actual apparatus remains part of the measurement.

The predicted rejection concerns the specified additive linear architecture. The main comparisons use standard quantum mechanics and an experimental null class with identifiable controls. A gravitational interpretation still requires an independently justified effective generator and physically accessible measurements.

## Reproduction

Main specification 8a0fb1034df2259f0d2d29520978263e346376d0 and the two-open-pulse diagnostic at 8488f2f. Use the RC2 pinned numerical environment and the following commands from this directory.

~~~sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B gate.py --output /tmp/grut-mediator-fresh.json
cmp RESULTS.json /tmp/grut-mediator-fresh.json
~~~

Recorded environment is Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The formula checks, source comparisons and numerical results are internal. Independent reproduction and apparatus calibration are pending.
