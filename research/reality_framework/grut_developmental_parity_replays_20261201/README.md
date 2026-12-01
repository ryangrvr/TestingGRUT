# V5 generative inheritance and the grand parity replay

1 December 2026. Archived the complete executable blocks from the 30 November research pages **GRUT 5 Generative Inheritance** and **GRUT Grand Parity Replay**. The files preserve the JavaScript bodies as retrieved, with the terminal line break. The JSON files are fresh, complete standard output from those exact sources. Numeric comparisons below use the reported result tables from the same source pages.

| Source | Inputs and observed result | Output |
|---|---|---|
| [V5 generative inheritance](v5_generative_inheritance.js) | Three axes, two slots, 72 probes per axis, 40,000 parents, seed 1521035701. Exact expected functional offspring per parent 1.110071 learned, 0.441751 erased, 0.107226 stale. Seeded counts 44,396, 17,523 and 4,319. | [Raw JSON](v5_generative_inheritance.json) |
| [Grand parity](grand_parity.js) | 192 starts per condition, finite stock of 160 cassettes and 35,200 donor packets per start, base seed 2262093179. Under reversals, full-contrast successors per observed window were 1.179422 adaptive, 0.966416 fixed inheritance, 1.041603 always survey. The adaptive arm had 27 starts with at least two recoveries and a depth-17 confirmed witness. | [Raw JSON and ancestry](grand_parity.json) |
| [Companion population audit](v5_population_audit.js) | Separate V5 funding, lease solvency and multitype population calculations with the inputs and seeds in the script. | [Raw JSON](v5_population_audit.json) |

## Reproduction

Use Node.js v24.22.3, the version used for this recovery. The files import no packages. Each source contains its arrays, calibration, initial conditions, seed prescription and its original checks. To compare full output and verify the exact source files and archived outputs:

~~~sh
sha256sum -c SHA256SUMS
for replay in v5_generative_inheritance grand_parity v5_population_audit; do
  node --check "$replay.js" || exit
  scratch=$(mktemp)
  node "$replay.js" > "$scratch" && cmp "$scratch" "$replay.json" || exit
  rm "$scratch"
done
~~~

Exact enumeration, seed-based replication and repeated-output verification are distinct. The V5 code checks the normalization and physical payoff of its prepared packet, the survey mass and cost accounting, and agreement of its independent seeded path summaries with exact enumeration to an absolute tolerance of 0.025 for the registered comparisons. The grand replay checks the encoded packet law, contact-energy controls, and its integer work balance throughout a history. Its cluster intervals use starts as clusters. The raw output includes the reported witness and controls; it consists of the aggregates and the witness histories printed by the source. A second run of each script matched its archived standard output byte for byte on the stated runtime. Work matched the source tables. Independent reviewer reproduction remains pending.

## Scope of the result

The V5 learned, erased and stale conditions compare usefulness of a construction record under matched survey funds. Its calculation supplies the observation and docking law, the copy and reset cost model, the prepared packets and finite funding. The mean is per parent in the specified finite experiment. It does not supply indefinite population renewal.

The grand replay uses the same renewal rule across its modeled cassettes, including the initial payment and lease rule. It supplies the parity and valence grammar, encounter and control kinetics, finite usable work sources and environmental histories. Off-axis assay passers remain in the simulation. The comparison's primary per-window rate uses observed windows. Resource exhaustion and counts of qualifying starts are recorded separately. This is a finite effective integration benchmark, with physical generation of the source correlations, an unbounded resource budget and microscopic spacetime left open. Foundational verdict B/C.
