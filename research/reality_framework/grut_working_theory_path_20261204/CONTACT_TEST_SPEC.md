# Reversible bond writing with an explicit return mode

4 December 2026. This specification precedes the numerical comparison. It uses the living manuscript at 8be7aed2d740e8cb5840328560c2a5a58a6c7034 and the [saturated-bond obstruction](https://github.com/ryangrvr/TestingGRUT/blob/c49b38bc4f88b0f19b454ae6ed36c2290019ffca/research/reality_framework/grut_u1_differentiation_pilot_20261204/ANALYTICAL_RESULTS.md).

## Question and scope

Can a stationary reversible contact write a bond record, move that record out of the return mode, and leave an operating window for the written bond without making the full written sector invariant? Can that same mechanism single out a contact when all candidates are physically equivalent? This is a contact-level comparison using a supplied eligible pair or identical candidate pairs, one finite excitation and specified internal modes. The full evolving-graph test is a later comparison.

## Frozen single-contact Hamiltonian

Use $\hbar=1$ and one excitation. The ordered basis is vacant $|v\rangle$, provisional $|m\rangle$, and written bond with record excitation in mode $|b,j\rangle$ for $j=0,\dots,R-1$. The provisional and written states both reserve one link unit at each endpoint. The excitation is in the writer for the first two states and in a record mode for the other states. The model supplies matched bare excitation energies. In each exchange the sum of writer and record excitation numbers is one. The finite sector is interpreted as a reversible exchange on these occupations. Use
$$
H=|m\rangle\langle v|+|b,0\rangle\langle m|
   +\sum_{j=0}^{R-2}|b,j+1\rangle\langle b,j|
   +\mathrm{h.c.}
$$
from $|v\rangle$ at $t=0$. All terms and their adjoints are present throughout. The record modes are an internal coherent transport resource. They supply no graph of contacts between vertices.

The return exchange needs the record in the entry mode $|b,0\rangle$. The primary effect is occupancy of the written stage with the entry mode empty, namely $P_{\mathrm{away}}=\sum_{j=1}^{R-1}|b,j\rangle\langle b,j|$. The written effect includes the entry mode and has a separate reported probability. These are instantaneous occupation effects. The test adds no external measurement during the evolution.

## Registered comparisons

- Use $R=64,128,256$. Require $P_{\mathrm{away}}\ge0.95$ throughout $12\le t\le R/4$ via a uniform bound. Measure $t=0,1,2,4,8,12,(12+R/4)/2,R/4$. Check the finite sine-spectrum propagation against a sparse matrix exponential with probability and norm tolerance $5\times10^{-11}$. Compare with the reflected half-line formula and evaluate a finite-end correction over the entire registered interval.
- Keep the same allocated record modes and source exchanges and set the record-to-record hopping to zero. The writable effect can be populated and the away effect has zero support. A degenerate reservoir coupled only through a normalized superposition of its modes realizes the same accessible subspace after a change of record basis. The physical entry mode in that representation is the coupled superposition.
- Use $R=64$ and $m=2,8$ identical candidate links sharing a single vacant input. Supply $R$ record modes per candidate and only one excitation in total. Fix the initial coupling of each candidate at $1/\sqrt m$ so the norm out of the vacant state matches the single-candidate law. All subsequent rates are unchanged. At $t=12,14,16$ verify equal probabilities per candidate and equality of the summed away probability with the single-contact value. Record assignment to a candidate chosen in advance. The comparison tests exchange symmetry and supplies no preferred contact.

Preserve all three comparisons and their provenance. The larger research claim requires an independently specified mechanism for selecting actual encounters, finite resources counted per link or vertex, and full active readout and transport tests. A longer-lived response for a supplied eligible pair addresses one of these obligations.
