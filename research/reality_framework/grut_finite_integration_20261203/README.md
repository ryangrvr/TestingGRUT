# One Hamiltonian for memory, readout, repair and fuel recharge

3 December 2026 · Finite integration and preparation controls

**The prepared integration passes.** One stationary Hamiltonian restores the stored logical bit, writes its value to a pointer, carries out two internally generated and paid bit-flip repairs, and restores the batteries from finite local reserves. The unconditional probability of the joint outcome is at least **0.9999231163912 throughout the frozen window**, for every ordered pair of fault sites on the four-site cycle. The result includes two faults at the same site, at adjacent sites, and at opposite sites. The matched cuts and the defeat of an unlocalized clock preparation quantify the role of the supplied apparatus.

[Published R2 baseline](https://zenodo.org/records/23069654) · [Frozen integration specification](TEST_SPEC.md) · [Primary raw outputs](RESULTS.json)

| Clock and preparation | Cells | Common readout window | Joint probability |
|---|---:|---|---:|
| Engineered fixed rates, excitation in cell zero | 31 | \(0.90t_*\le t\le1.10t_*\), \(t_*=8\pi\) | Whole-window minimum \(0.9999231163912\) |
| Unit rates, same short track and times | 31 | Same five sampled times | Sampled minimum \(0.1242519573143\), a failed comparison |
| Unit rates, extended track, excitation in cell zero | 1,024 | \(225\le t\le275\) | Certified lower bound \(0.9938271604938\). Observed sample minimum \(0.9999236107989\). |
| Unit rates, extended track, initial clock uniform over positions | 1,024 | Any time | All-time upper bound \(0.00390625\) |

The extended unit-rate clock requires 993 more cells than the short fixture. Its window is centered at time 250 rather than about 25.13, with rates stated in the same model units. It keeps the supplied ordered track and the localized one-excitation preparation.

## Physical state and energy

The device contains four data bits on a cycle. The two logical labels are \(0000\) and \(1111\). Each site has one charged battery, a reserve of two energy quanta, two empty waste slots, two blank audit bits, and two fault-source bits. One source per round can be armed. The source flips are part of the time-independent Hamiltonian, and their locations are independent of the logical input. The local repair gates inspect the two neighbors, the center and its work resources. The prepared fault flags do not enter that test.

At a genuine repair, the elementary Hermitian exchange restores the disagreed bit, sets this round's audit, and moves one quantum from the battery to waste. The refill coupling exchanges an empty battery and occupied reserve for a full battery and a reserve lower by one. It is enabled by **this round's** audit, so the charged battery of a site repaired only in the first round stays charged in the second. A new audit slot records each later event. The first audit persists through a repair at another site on this route and the second repair uses the battery refilled after the first if both are at the same site.

For each hop the operator preserves the resource energy \(E=\sum_i(F_i+R_i+\sum_r W_{ir})\). This is a conserved bare energy of the explicit device registers. At initialization the battery, reserve and waste totals are \(4,8,0\). After two repaired faults they are \(4,6,2\). All exchanges conserve that sum, including their inverses. The recharge transfers energy from a prepared store. The source capacity and the space for waste are finite. A clock excitation contributes at most an additive constant of bare energy, and the one-excitation sector is conserved.

Both battery debits and refills are verified at their transition on the physical history. For a double hit on site 0, the first debit and refill occur when the clock first crosses into cells 5 and 9, and the second at cells 17 and 21. In continuous evolution these crossings appear as amplitude over a range of clock cells. The unconditional weights of the respective depleted intervals peak at 62.51% at \(0.3064t_*\) and 54.68% at \(0.5754t_*\). The batteries are full and the debits and audit records are present jointly with readout in the completion window.

## Hamiltonian and readout

Let \(U_j\) be the local involution associated with entering clock cell \(j\), acting on the device and identity outside its support. Neighboring clock cells are physically adjacent. An acting hop is supported near the local gate. Define \(V_0=I\), \(V_j=U_j\cdots U_1\), and the unitary \(\mathcal V=\sum_j |j\rangle\langle j|\otimes V_j\). For a physical clock chain \(H_C\),

\[
H=H_{\rm bare}+\mathcal V(H_C\otimes I)\mathcal V^\dagger
  =H_{\rm bare}+\sum_{j} h_j\left(
  |j+1\rangle\langle j|\otimes U_{j+1}+\text{h.c.}\right).
\]

The two forms give the physical local terms and the exact history-sector representation. The reachable calculation enumerates forward and reverse hops from the prepared state. All 86 assignments of the registers read by the four acting gate types pass the involution and energy checks, with spectators left unchanged. Each nominal basis input produces one configuration at every clock cell, including the inward traversal induced by the adjoint. The codeword's majority label is preserved on these reachable histories.

The pointer records a logical **basis** value by a controlled exchange at site 0. Its blank state is distinct from either written value. For an encoded Bell input with an untouched reference, the target includes the pointer:
\[
(|0_R\rangle|0000\rangle|P_0\rangle+|1_R\rangle|1111\rangle|P_1\rangle)/\sqrt{2}.
\]
The remaining physical records are independent of the logical label. This verifies joint quantum coherence through the readout and both repairs. Discarding the informative pointer at the exact terminal transfer time gives a memory-only Bell fidelity of \(1/2\). The device has a readable and retained logical basis value, and the quantum phase is held in the joint memory-and-pointer state.

The clock rates of the short fixture are \(h_j=g\sqrt{(j+1)(30-j)}\), \(g=1/16\). The largest is \(0.9682458366\). The weights give the standard symmetric-spin rotation \(H_C=2gJ_x^{(15)}\), so the clock law from cell zero is binomial with 30 trials and \(p=\sin^2(gt)\). In all 25 tested preparations, the target device output exists identically at every clock cell from 25 onwards, and the pointer is blank before then. The coherent and basis joint probabilities therefore equal \(\Pr(\operatorname{Bin}(30,p)\ge25)\). The minimum over the fixed window occurs at its endpoints, which gives the first bound in the table. The short unit-rate comparator uses exactly the original sampled times. [Circuit-to-Hamiltonian construction](https://arxiv.org/abs/1311.6101) · [Perfect state transfer](https://arxiv.org/abs/quant-ph/0309131)

### Controls

Cutting any of repair, refill, or readout gives zero measured joint success in the matched two-hit case. Starting the twice-hit site with an empty reserve leaves its battery depleted after the first repair, and its second audit slot and waste slot stay empty. The second fault remains present. The replay records the terminal stores and all five readouts for these controls. The data check fractional outcomes here in a finite closed Hamiltonian and make no apparatus or statistical calibration claim.

## Equal-rate extension

The longer clock retains the first 25 acting hops. Its remaining physical cells supply idle propagation with **all** hops of unit strength. Because the clock motion is unitarily conjugate to the same device history, joint success is the probability of reaching cell 25 or later. The same gate order and work resources apply to every fault arrangement.

For the half-line clock from cell zero, reflection at the absent cell \(-1\) gives amplitude \((-i)^k[J_k(2t)+J_{k+2}(2t)] = (-i)^k(k+1)J_{k+1}(2t)/t\) at cell \(k\). The image construction is obtained by subtracting the full-line evolution from cell \(-2\). Parseval for the full-line Fourier solution gives \(\sum_{m\ge1}J_m(2t)^2\le1/2\). It follows that the norm of the unfinished part on cells 0 through 24 is at most \(25/(\sqrt2\,t)\).

For the finite tail, sever the half-line bond between cells 1023 and 1024. With position operator \(X|k\rangle=k|k\rangle\), exponential conjugation bounds \(\|e^{\mu X}\psi(t)\|\) by \(e^{2t\sinh\mu}\) from a localized initial state. Indeed the anti-Hermitian part of the conjugated generator has norm at most \(2\sinh\mu\). Duhamel's formula then bounds the norm difference caused by the cut by \(t\exp(-1023\mu+2t\sinh\mu)\). At \(\mu=1\), throughout the entire tested interval this is at most \(7.37\times10^{-162}\). Combining the two bounds gives
\[
p_{\rm joint}\ge1-\left(\frac{25}{\sqrt2\cdot225}+7.37\times10^{-162}\right)^2
>0.9938271604938.
\]
A finite discrete sine transform and a sparse exponential agree on the unfinished-cell amplitudes to \(6.3\times10^{-14}\). The recorded verification evaluates the sparse exponential separately at each absolute time. A preliminary large-start interval call overflowed and was discarded. [Uniform specification](UNIFORM_SPEC.md) · [Uniform raw outputs](UNIFORM_RESULTS.json)

## First preparation control for emergence

Keep all other data fixed and change where the one clock excitation begins. In the conjugated history representation, a preparation with a blank device \(x\) and clock localized at \(j\) has conserved device-sector label \(V_j^\dagger x\). A completed-device target \(y\) at cell \(k\) requires sector \(V_k^\dagger y\). These labels are exact orthogonal basis configurations. The calculator checks every readout before cell 25 as well as the late sector. It finds no early output compatible with any initialized clock cell across the 32 double-fault basis cases. The compatible late-output sectors are supplied only by the first one, two, three, or four cells, according to the location of the first prepared fault.

If \(C\) is this set of eligible cells, joint success at **any** time for a pure initial clock state \(\chi\) is bounded by \(\|\Pi_C\chi\|^2\). It follows from the conserved sector label and holds regardless of the duration of the run. For incoherent uniform initial positions the bound is \(|C|/D\), with \(D\) clock cells. The maximum over the two-fault family is \(4/31\) for the short track and \(4/1024\) for the long track. For a Haar-random pure clock state on the long track, the mean eligible weight is at most \(4/1024\). Markov's inequality then limits the fraction that can **ever** attain 0.99 joint success to \(4/(0.99\cdot1024)\), under 0.395%. The result changes the initial clock placement alone. It measures a specific preparation dependence in this architecture. [Preparation specification](CLOCK_PREPARATION_SPEC.md) · [Preparation raw outputs](CLOCK_PREPARATION_RESULTS.json)

## Research ordering

1. **Integration.** The finite device passes the declared four-process joint test. The prepared encoding, host cycle, register supply, quantum clock and route are specified physics inputs.
2. **Emergence.** An appropriate next comparison removes the supplied ordered track. Freeze a local encounter and assembly law, the allowed preparations, and the observable for an extended connected component with a physically generated readiness record. Measure its yield and dwell time on independently defined ensembles at increasing sizes. Those ensembles need to specify their conserved resources and the distribution of initial clock or signaling roles. Report the conditional results for localized seeds together with the uncontrolled-preparation yield. In the present fixture even the one change to clock placement is enough to eliminate typical success under the numerical criterion.
3. **Geometry.** Probe the same developed regions with independent carriers. Compare their volume growth and arrival profiles, including collective exterior leakage and virtual paths. A logarithmic hierarchy of tree depths has no such calibrated spatial or causal inference by itself.
4. **Validation.** Compare the independently reconstructed archives and the first predeclared distinctive measurement after the preceding targets are in scope. The archival R2 reproducibility record and the mediated-interaction comparison supply defined baselines.

## Replay

Use Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. At the archive root, verify the checksum manifest first. Run the following from this packet directory.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
replay=$(mktemp -d)
python3 -B integration.py --output "$replay/RESULTS.json"
python3 -B uniform_integration.py --output "$replay/UNIFORM_RESULTS.json"
python3 -B clock_preparation.py --output "$replay/CLOCK_PREPARATION_RESULTS.json"
cmp RESULTS.json "$replay/RESULTS.json"
cmp UNIFORM_RESULTS.json "$replay/UNIFORM_RESULTS.json"
cmp CLOCK_PREPARATION_RESULTS.json "$replay/CLOCK_PREPARATION_RESULTS.json"
~~~

The archived figures are mathematical and in-house computational results. The foundational absence of an independently selected microscopic law remains a separate question.
