# Realization by independent record probes

13 December 2026 · GRUT first-realization continuation

A retained distinction can organize the next one through an actual interaction. Keep a candidate direction as a readable record. Give two independent carriers of the current record the same binary probe. Replace the candidate by an unbiased proposal only when both probes reject it. A candidate that remains distinguishable by the current record tends to persist. A reading at an independent clock tick has exactly the directional distribution of the first-realization law in steady operation. The rule therefore has a finite quantum implementation and operational tests of its critical independence premise. [First-realization model](https://github.com/ryangrvr/TestingGRUT/blob/1611c6526baae24c9bd7a21f000162e885f60d56/research/reality_framework/grut_first_realization_20261213/REPORT.md)

The physical marker of a realization in this implementation is an independently timed, retained output label. Two receivers can acquire and subsequently use that label. The prior premise that a realization is experienced supplies the consciousness-first reading of this construction. The instrument itself is specified entirely by records, reversible interactions and probabilities.

## 1. An interaction that writes and retains a distinction

Write the response record as $X=tI+\mathbf x\cdot\boldsymbol\sigma>0$. A separately prepared carrier of its binary response has state $\rho=X/\operatorname{tr}X=(I+\mathbf b\cdot\boldsymbol\sigma)/2$, with $\mathbf b=\mathbf x/t$ and $\beta=|\mathbf b|<1$. The physical preparation supplies two carriers in $\rho\otimes\rho$ at each trial. The candidate label specifies a direction $\mathbf n$. Probe each carrier with
$$
P_{\mathbf n}=\frac{I+\mathbf n\cdot\boldsymbol\sigma}{2},
\qquad Q_{\mathbf n}=I-P_{\mathbf n}.
$$
The negative probability on each carrier is $s(\mathbf n)=(1-\mathbf b\cdot\mathbf n)/2$. Write each result into its own two-state flag. The event that replaces the candidate is the conjunction of two negative flags. Independent sources give the per-tick replacement probability $q(\mathbf n)=s(\mathbf n)^2$.

The interaction is reversible in a finite apparatus with a set of calibrated direction labels. Each witness can write its flag with $P_{\mathbf n}\otimes I+Q_{\mathbf n}\otimes\sigma_x$, conditioned on the current label. A controlled swap of the candidate and a fresh proposal, conditioned on the two flags, replaces the candidate and leaves the previous value in the proposal register. A controlled addition of the resulting orthogonal label into each of two blank reader registers makes a public record. A complete tick takes two fresh probe carriers, two flags and a proposal register. A readout also takes two label registers. Each gate is unitary. The complete inverse uses the old label, flags, probe systems and reader data. Finite repetitions can use a prepared tape of fresh resources and an internal tick counter.

The replay uses complex carriers, purified inputs and a coherent superposition of candidate and proposal labels. For both independent and copied flags the two reader registers agree exactly in the computed distribution. Their joint probabilities agree with the reduced classical transition to $1.2\times10^{-16}$. The complete inverse recovers the initial state to $2.8\times10^{-16}$ in state-vector norm. Thus the public label criterion has a direct readout and an inverse-process control. Independent access and conditional independence of the probes have different experimental signatures. [Le and Olaya-Castro, *Strong Quantum Darwinism and Strong Independence Are Equivalent to Spectrum Broadcast Structure*](https://doi.org/10.1103/PhysRevLett.122.010403)

## 2. The direction selected by retention

Let $\mu$ be the uniform proposal measure in the fixed receiver calibration. The transition from a candidate $n$ holds it with probability $1-q(n)$ and draws afresh from $\mu$ with probability $q(n)$. For $q$ bounded below by a positive number, the stationary occupancy satisfies
$$
\pi(dn)=\frac{\mu(dn)/q(n)}{\int\mu(dn')/q(n')}.
$$
Indeed, $\pi(dn)q(n)=R\mu(dn)$, where $R=1/\int \mu/q$ is the mean stationary replacement rate. This also gives detailed balance. A read during a steady sequence samples the occupancy. Reads triggered by a replacement sample $\mu$. These clock choices are experimentally distinguishable.

For independent probes and $\mu=d\Omega/(4\pi)$,
$$
\pi(dn)=\frac{1-\beta^2}{(1-\mathbf b\cdot\mathbf n)^2}\frac{d\Omega}{4\pi},
\qquad R=\frac{1-\beta^2}{4}.
$$
This is the aberration law for a direction uniform in the rest frame of $X$, expressed in the comparison frame. This equivalence uses proposals and probes calibrated in the same frame. The dependence on their calibration at finite times and under successive updates is examined in the [cumulative calculation](../cumulative_renewal/REPORT.md). The retained-state probes produce the direction law using the Born probabilities available from the source. The uniform proposal distribution and the binary flags suffice to operate the effect. For a calibrated $X$, its sampled direction can be converted to the elementary increment of the parent model. Put $U=X/\sqrt{\det X}$ and $K=\ell(1,\mathbf n)/(U^0-\mathbf U\cdot\mathbf n)$ in the response coordinates. Then $K^2=0$ and $U\cdot K=\ell$. The replay verifies the second-stage increment costs and interval. This is a separate calibrated normalization of the selected ray. [Arrighi and Patricot, *A Note on the Correspondence between Qubit Quantum Operations and Special Relativity*](https://arxiv.org/abs/quant-ph/0212135)

At $\beta=1/2$, write $z=\hat{\mathbf b}\cdot\mathbf n$. The stationary probabilities are $\Pr(z>0)=3/4$ and $\Pr(z>1/2)=1/2$. The mean residence of a label pointing along $\mathbf b$ is 16 ticks, compared with $16/9$ ticks in the opposite direction. The mean residence for a fresh uniform proposal is $16/3$ ticks. These predictions concern the current qualifier stage, prior to writing the next cumulative record.

The matched control copies one probe flag to the second receiver. Each individual flag has exactly the same probability as in the independent arm. Its joint rejection probability is $s$, so its occupancy weight is proportional to $(1-\beta z)^{-1}$. A direction-blind throttle equalizes the average replacement rates and leaves this weight unchanged. The continuous throttle at $\beta=1/2$ is $(3/8)\log3$. The replay calculates the exact rate match for its finite grid.

| Fixed-clock readout at $\beta=1/2$ | Independent probes | Copied flags, rate matched |
|---|---:|---:|
| Forward hemisphere | 75.0000% | 63.0930% |
| Cap with $z>1/2$ | 50.0000% | 36.9070% |
| Aligned-to-opposed mean residence ratio | 9 | 3 |
| Mean stationary replacement rate, continuum | 3/16 | 3/16 |

The numerical replay with 65,536 independent episodes per arm reads after the 128th tick and gives forward frequencies of 75.1770% and 63.0112%. A replacement-triggered readout and a fixed uniform seed-frame process have a forward probability of one half.

### A conditional dimension constraint

The dimension can be left open within the family of additive binary response models with directions on $S^{d-1}$. Take $d\ge2$, responses $s(n)=(1-\mathbf b\cdot n)/2$ and all probes on the sphere. Positivity against all such probes gives the response cone $t\ge|\mathbf x|$ in $1+d$ coordinates. In a boost along the comparison axis, the rest-frame cosine is $u=(z-\beta)/(1-\beta z)$. Relative spherical area is proportional to $(1-z^2)^{(d-3)/2}dz$ times the transverse spherical measure. Replacing $z$ by $u$ and using $1-u^2=(1-z^2)(1-\beta^2)/(1-\beta z)^2$ gives the rest-frame direction density in the comparison coordinates proportional to $(1-\beta z)^{-(d-1)}$.

If a spontaneous replacement requires $m$ independent negative observations of a binary response, the hazard is $s(n)^m$ and the stationary density is proportional to $(1-\beta z)^{-m}$. For any nonzero $\beta$ these laws agree for every direction exactly when $m=d-1$. Thus the **two-witness rule for overwriting the active candidate** selects **three spatial response directions** in this family. The premise is that two conditionally independent probes must both reject the candidate before its replacement. The copied-flag arm can already give two readers a shared label, so the fact that a label can be read publicly does not fix the number of independent probes. This argument leaves the dimension open at the start. It uses the additive binary response family, the memoryless renewal form and the covariant update law of the first-realization model. Identifying response dimensions with measured spatial dimensions requires the independent physical correspondence proposed there.

## 3. Public records formed by independent histories

Two histories can run this process with distinct initial labels and independent proposal and probe supplies. Send their retained labels and tick marks to a common comparison receiver. The comparator writes the first equality into a persistent register. A reversible comparator maps the blank equality flag to the truth value of the comparison and retains both inputs. Thus the meeting readout has an explicit physical address. It uses finite receiver resolution and requires a causal comparison of the records. The two histories need no coordinated choice of directions.

On a uniform alphabet of $M$ labels, each tick has probability at least $q_{\min}^2/M$ to produce a shared label, conditional on any previous labels. Both candidates can replace and independently draw the same label from the same proposal alphabet. The first equality is therefore eventually registered with probability one. The recorded first equality persists even if the active candidates later diverge. A coarser hemisphere readout yields a stationary agreement probability of $p^2+(1-p)^2$. It is $0.625$ for independent probes and about $0.534285$ for copied flags.

The lifetime of a finer shared record has a separate exact prediction. In stationary operation two independent histories have current equality probability $D=\sum_i\pi_i^2$. The probability per tick of ending an equality run is
$$
F=\sum_i\pi_i^2\left(1-\sum_jP_{ij}^2\right)
=\frac{1-1/M}{M}\,(2R-R^2).
$$
The second equality uses $1-\sum_jP_{ij}^2=(1-1/M)(2q_i-q_i^2)$ and $\pi_iq_i=R/M$. Flow into and out of equality balances at stationarity. Hence both arms create agreement runs at the same rate when $R$ is matched. Their mean duration is $D/F$.

| Two independent histories, 32 polar labels | Independent probes | Copied flags, rate matched |
|---|---:|---:|
| Rate of entering agreement per tick | 0.01029257 | 0.01029257 |
| Fraction of ticks in agreement | 0.04509036 | 0.03451518 |
| Mean duration of agreement, ticks | 4.38086418 | 3.35340734 |
| First equality by tick 512 from opposite labels | 0.99588644 | 0.99579698 |

Here a shared current record lasts 30.6% longer with independent probes. The first-meeting probabilities are similar in this matched example. The replay computes them by repeatedly applying the independent joint transition and removing mass when the labels agree. The finite polar labels specify the comparison resolution. In the continuous model an exact match of independent directions has measure zero.

## 4. Which physical resource the law needs

Suppose the refresh decision is stateless except for the current direction, receives a single fresh qubit per tick, and uses fixed ancillary resources and a uniform proposal. Any replacement probability $q(n;\rho)$ then has the affine form $\operatorname{tr}(E_n\rho)$. The target stationary law for a given $\mathbf b$ requires the shape
$$
q(n;\rho_{\mathbf b})=A_{\mathbf b}(1-\mathbf b\cdot n)^2
$$
with a positive orientation-independent factor $A_{\mathbf b}$. Take $\rho_+,\rho_-$ with opposite Bloch vectors $\pm\beta\hat{\mathbf z}$ and $\rho_0=(\rho_++\rho_-)/2$. The target law at $\rho_0$ requires a constant refresh probability. But the average of the two target hazards at the opposite inputs has a strictly positive $z^2$ coefficient $\beta^2(A_++A_-)/2$. It is incompatible with the affine midpoint identity. Even an input-dependent overall replacement rate leaves the obstruction intact. Two independent copies achieve the target within this decision class. The proof does not constrain a device with an accessible preparation label or a witness kept across several probe uses.

A separate direct readout test uses a cap at $z>c$ when the Bloch axis is known. With $p=(1+\beta)/2$ the cap probability is
$$
f_c(p)=\frac{(1-c)p}{1+c-2cp}.
$$
For $c=1/2$, the prepared values $\beta=-1/2,0,+1/2$ give $0.10,0.25,0.50$. Affinity of a one-copy test would require the middle value to equal $0.30$. A fixed test on any bounded number of copies yields a polynomial in $p$ and therefore cannot reproduce this rational probability on an open interval. There is an exact terminating trial with a random number of copies. Probe along the known axis and mark a plus with probability $(1-c)/2$ or a minus with probability $(1+c)/2$. Repeat if neither mark is written. The first mark is plus with the displayed probability. The mean number of probes is $2/(1-\beta c)$. This optional cap readout uses random stopping, whereas the directional retention mechanism uses a regularly scheduled read. [Experimental precedent for probability transformations with quantum preparations](https://pmc.ncbi.nlm.nih.gov/articles/PMC6357723/)

## 5. Fixed-time test and boundary of the claim

For a physical comparison prepare $\beta=1/2$ by source tomography, calibrate the proposal distribution and measure the conditional joint flag probabilities with the candidate held fixed at each grid label. Then read the final candidate after 128 ticks in both arms with the same independently set clock. The source for each arm is separated from the information about which proposal was drawn except for the declared probe interaction. Read both outcome flags in the calibration. In the main test compare the final labels, refresh rates and durations of shared records with the same source and the same mean replacement rate.

For a memoryless transition with $q\ge q_{\min}$ the bound on the total variation from stationarity after $m$ ticks is $(1-q_{\min})^m$. A shared uniform proposal can be coupled for all current labels with probability $q_{\min}$ per tick. For the independent arm, assume a calibrated per-direction error $|q-s^2|\le0.005$. At $\beta=1/2$, $s^2\ge1/16$, and the occupancy reweighting relative to the ideal law is proportional to a factor between $1/(1+0.08)$ and $1/(1-0.08)$. A lower bound on any event of ideal probability $p$ is consequently
$$
\frac{p(1-0.08)}{p(1-0.08)+(1-p)(1+0.08)}.
$$
The midpoint-rule resolution error of the 512-bin grid and the finite-time contraction then give a forward bound above $0.71822$ for independent probes. With the same mean replacement rate, the ideal copied arm is below $0.63094$. For 800 independent preparations, a threshold of at least 546 forward records has binomial tail below $0.001576$ at a control bound of $0.632$ and power above $0.9877$ at a success bound of $0.718$. These are prospective checks of the physical probe and persistence law.

The construction identifies an actual kind of observable event in an apparatus and ties the former symmetry law to a measurable resource, independent reproduction of a record response. The closed unitary implementation also fixes the scientific boundary. Its observed statistics can arise under ordinary quantum dynamics. The interpretation of a retained distinction as an experience still needs independent content to select it physically. The experiment has been calculated and replayed in a finite model. A native instance of the process in nature and a physical identification of experience remain open. B/C remains program-wide.

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B replay.py --output replayed.json` with Python 3.12.16 and NumPy 2.3.5. The replay checks the finite chain, the two readers and inverse unitary, the matched lifetime law, exact binomial tails and the cap protocol. [Replay](replay.py) · [Recorded output](results.json)

