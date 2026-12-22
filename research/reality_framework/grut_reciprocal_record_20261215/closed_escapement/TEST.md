# Can the repair clock stay in time and pay for itself?

22 December 2026. Written and pushed before any motion was computed on the new charts. Parent: [the conversion test](../autonomous_conversion/REPORT.md), where the finite-stock clock missed gates at every size and the heat could not be paid for. Development used only charts 162 and 169 and is recorded, with what failed, in [DEVELOPMENT.md](DEVELOPMENT.md).

## The system

Each path keeps its pilot, hand and finite spins. One Hamiltonian covers all of them:

$$H=\frac{p^2}{2m}+V_{\rm ramp}+H_{\rm spin}(x)+\frac{J^2}{2I}+\kappa\,w\cos 18\varphi+gW(\sin\psi_i-\sin\psi_j)$$

Two things are new.

1. **Matched lower chamber.** Its length is $\sqrt{1-16u}\,(1-2d)/18$ and its aperture is wider by $d$ on each side. Here $u$ is the spins' ground-energy cost at the foot and $d$ the delay of one ramp, both computed from the spin Hamiltonian for that path length and that $s$. Eighteen bounces and two loaded ramps then take the time they would take with no spins. No number is fitted to a missed gate.
2. **Teeth on the hand.** The hand gets a finite inertia and an eighteen-tooth potential of strength $\kappa=3\times10^{-6}$ just inside each aperture. A late pilot is pushed on, an early one held back, and the hand's energy changes by the same amount. The hand's rotation holds the parent's $1/64$ plus an equal share, per unused port, of its site's unspent formation balance.

Both are supplied. The test asks whether they work and why, not whether growth produces them. The gates, the ramp, the spins and the initial phases are the parent's. Nothing is measured, reset or refuelled.

## Charts and arms

Charts 170 to 189 were grown for this test and have never been used. The main test takes the first four whose core has only three- and five-leg paths: 170, 172, 173 and 175. The spin tables cover only those lengths. The five-leg forecast concerns rare events, so it takes all fourteen such charts, with 484 five-leg paths. Charts 171, 184, 185 and 189 have a seven-leg path, and 174 and 187 have no core pilots. The choice used path lengths alone, before any motion was computed. [charts.json](charts.json) holds the seeds and hashes. $s=8192$ and time 900 unless stated.

| Arm | Chamber | Teeth | Hand energy |
|---|---|---|---|
| original | parent's | none | |
| matched | matched | none | |
| teeth | matched | $+\kappa$ | $1/64$ and the local share |
| reversed | matched | $-\kappa$ | same |
| light | matched | $+\kappa$ | $1/64$ only |
| mismatched | matched to $s=4096$ | none | |

`batch.py` is the primary calculation for three-leg paths, 98% of the core. It keeps all 121 even spin states and uses no tables. `wheel.cpp` runs the whole core with five-leg paths, neighbours, heat, the ledger and reversal, using 24 levels.

## Gates

Fractions are of three-leg pilots with at least one missed gate by time 900. Each must hold on every chart named. [score.py](score.py) assigns every verdict.

| Gate | Condition | Charts |
|---|---|---|
| original | at least 45% | all four |
| matched | at most 8% | all four |
| teeth | at most 4%, and fewer than matched | all four |
| reversed | at least 15% | all four |
| light | at least 20% | all four |
| mismatched | at least 25% | all four |
| reset law | pooled count of late pilots in the original arm within 20% of the forecast at 60, 120, 240, 480 and 900 | pooled |
| drift law excluded | the rival overshoots by at least 50% at 240 | pooled |
| five-leg | first missed return, precision and recall at least 80%, and fewer errors than without neighbours | fourteen, pooled |
| machine agrees | the four main arms meet the same limits in the other solver | 170, 172 |
| weak heat is carried | teeth with $g=2^{-12}$, at most 4% | 170, 172 |
| strong heat breaks timing | teeth with $g=2^{-8}$, at least 35% | 170, 172 |
| hands do not pay for heat | hands supply under half of the heat at $2^{-8}$ | 170, 172 |
| heat below a thousandth | heat under $10^{-3}$ of gross repair work at $2^{-12},2^{-10},2^{-8}$ | 170, 172 |
| teeth last longer | by 2700, at most half the misses of matched | 170, 172 |
| smaller stock | at $s=4096$ and 2048: original at least 60%, teeth at most 6% and 10% and fewer than matched | 170, 172 |
| step converged | doubling the ramp steps changes at most 2% of pilots | 170 |
| reverses | every coordinate returns within $10^{-6}$ after 60 units each way, with heat | 170, 172 |
| energy | drift at most $2\times10^{-3}$, spin norm within $10^{-7}$ | 170, 172 |

Two demands carry over from the parent and are **expected to fail**:

- **Strict service.** No missed gate anywhere and five trips on every path.
- **Seventy percent of repair.** Exported heat at least 70% of gross repair work. The whole unspent formation balance of the core is only about a tenth of the repair work in one run.

## The forecasts

[forecast.json](forecast.json) comes from `foresee.py`, which evolves no spins.

- **Reset law.** The lower chamber opens at the first bounce inside its window, so it squeezes the phase back into the window on every trip. Being late is then a fresh risk each trip, not a debt that builds up.
- **Drift law**, the rival. The lower chamber hands back the phase it received, so the delays add.
- **Five-leg paths.** The lower gate needs a square of closed neighbours. The forecast follows every pilot in the core to know which neighbours are away.

The reset law forecasts counts only. On the used charts it picked the right individual pilots better than chance for the first two trips and no better than chance by 900.

## Reading the result

If matched passes and mismatched fails, the lost time is the ramp delay, and a chamber of the right size removes most of it. If teeth passes while reversed and light fail, the hand locks the pilot, and it needs the formation energy as a flywheel. A failure of any one of these is reported as such and the arm is not retuned on these charts.

Not tested here: the distant signal under the new chamber, entanglement between paths, how growth could produce either part, and any physical units.
