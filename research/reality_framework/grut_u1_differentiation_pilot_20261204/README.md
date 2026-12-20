# GRUT differentiation-first pilot

4 December 2026 · Finite exact dynamics and independent labelled checks

## Verdict

The original all-pair law fails the joint growth, service and delivery test. It also fails the prepared-organization screening test. Saturated-bond protection makes a prepared region much less accessible to the exterior while leaving the formation and joint service gates unmet. This supports studying physically generated and maintained boundaries. The current experiments leave the program verdict B/C.

The starting points are the [capacity-one differentiation experiment](https://github.com/ryangrvr/TestingGRUT/blob/d155fc4bc2a76a804f4ba644b47818ae846ef789/research/reality_framework/grut_u1_differentiation_first_20261201/README.md), the [capacity-two growth calculation](https://github.com/ryangrvr/TestingGRUT/blob/98614c171c78103b686e2e3558f8dcb0c2d6664c/research/reality_framework/grut_edition1_controls_20261201/README.md), and the [U₁ microscopic proposal](https://github.com/ryangrvr/TestingGRUT/blob/df36bea2868b47962137f7466e3d9bfbec04a4ff/books/GRUT_WORKING_THEORY.md#chapter-13-a-law-capable-of-building-causal-boundaries).

[Primary specification](TEST_SPEC.md) · [Stabilization controls](FOLLOWUP_SPEC.md) · [Exterior receiver](RECEIVER_SPEC.md) · [Analytical results](ANALYTICAL_RESULTS.md)

## Growth and joint service

The stationary graph law adds and reverses allowed links on every pair, without a supplied encounter graph. A marked root runs a finite local fault, repair, audit, recharge and release device. Its own stock occupancy controls repair. A local latch records whether the probe has left its slot. The root's battery, reserve and waste carry exactly two energy quanta at every stage. Active hopping and graph exchange both continue after release. The two independently coupled probes use occupied edges or a combination of edges and two-link relays. The large-component readout checks the current source component, and the joint effect requires delivery away from the source in that component with the audit and restored battery.

The rows summarize the worse and best probabilities over the registered samples, both probes and both declared preparations, using the two largest tested systems for each capacity.

| Primary screened law | Minimum large source component | Minimum joint success | Maximum joint success | Frozen joint threshold |
|---|---:|---:|---:|---:|
| Capacity two, \(N=6,8\) | 23.6478% | 1.2386% | 12.0444% | 15% at each sample |
| Capacity three, \(N=6,7\) | 64.5562% | 2.2584% | 9.8092% | 15% at each sample |

Capacity three meets the 60% formation criterion at every registered point. Both capacities miss the joint criterion. The repair cut yields zero recharge and joint delivery. The initial graphs are empty or a coherent sum of one-bond configurations. Total link capacity is the same in both starts. The measurements concern one paid root service at a supplied device. They leave encoded quantum memory, fault-location selection, repeating service and trajectory retention of an untagged region untested.

## Prepared regions and causal access

The primary screening gate misses both the relative exterior-delivery and enlarged-receiver distance criteria at every registered point. Cutting only weak hops leaves a large carrier escape. A new occupied bond can connect sites in the two initially separate cycles after their endpoint bonds release. It supplies a strong carrier channel once it forms. Shortcut amplitudes start at order \(t^4\) on two definite saturated cycles in the contact-only model, and order \(t^3\) in the screened model with the weak hop. The separate cross-link exchange cut supplies the reference partition for that causal diagnostic.

Eight-site single-edge probe at \(t=4\), always from two prepared cycles.

| Graph and carrier law | Carrier in exterior | Trace distance with exterior graph registers and carrier | Trace distance with all graph registers and exterior carrier | Tagged region retained |
|---|---:|---:|---:|---:|
| Original screened law | 21.7259% | 21.9392% | 51.1219% | 0.9880% |
| Cut weak carrier hops, keep original graph exchanges | 21.3318% | 21.5405% | 51.2506% | 1.0457% |
| Cut cross-link graph exchanges, keep weak screened hops | 4.5174% | — | 34.8705% | 0.2100% |
| Cut cross-link graph exchanges and weak hops | 0 | — | 36.6586% | 0.2183% |
| Slow saturated bonds by a factor of four | 0.6694% | 0.8394% | 53.4576% | 72.7962% |
| Disable graph exchange | 0 | 0 within numerical precision | 49.1162% | 100% |

The strictly exterior diagnostic keeps only graph links with two endpoints in the exterior. The all-graph receiver has access to occupations and coherences inside the prepared sender region. At eight sites the initial graph is a coherent sum of different labelled cycles on the same vertex sets. A probe that stays inside can change coherences of the graph it traverses. This explains why the graph-cut reference has substantial all-graph contrast while its strictly exterior contrast vanishes.

The one-quarter saturation guard and the uniform one-quarter slowdown each satisfy the inside carrier, absolute exterior and relative exterior carrier criteria at all 12 registered points on prepared regions. Each misses the all-graph criterion at eight of those points. The strictly exterior follow-up at eight sites and \(t=4\) gives 0.8394% for the single-edge probe and 0.4676% for the edge-and-relay probe under the saturation guard. The positive result concerns prepared-region transport at that point. The saturation guard drops the worst capacity-three formation probability to 50.7201% and leaves the worst joint probability at 2.4179%. The uniform slowdown drops formation and joint service still further.

## The next physical constraint

A reversible guard that completely forbids deletion of a saturated bond also forbids entry into any specified fully saturated isolated component from outside its sector. A finite release rate restores both channels. The useful constructive target is a bond with a physically specified writing and release mechanism that suppresses newly opened long shortcuts on productive trajectories. Its auxiliary registers and channels have to appear in the actual propagation and resource account.

There is also a positive conditional bound. Protect only a cut around a localized source on a known arc. Duhamel propagation and exponential weighting bound all-graph plus exterior probe contrast in the full model even with reconfiguration and local service active. At the inherited dilution \(g_N=(N-1)^{-1/2}\), prepared cycles of length proportional to \(N\) can support a vanishing exterior contrast at \(T=N^\alpha\) for every fixed \(0<\alpha<1/3\). The hypothesis fixes a known saturated arc, which current growth data do not establish as typical. At capacity two the occupied-link ball volume is at most linear. [Proof and scale controls](ANALYTICAL_RESULTS.md)

## Reproduction

The primary, stabilization and exterior-receiver specifications were frozen in that order, before their respective runs. The stabilization and exterior choices followed the earlier observations. The rates were selected once for each diagnostic and no outcome was reclassified as a primary pass.

The quotient retains every elementary graph and carrier route. A separate full labelled matrix oracle checks 24 comparisons at four sites, with maximum operator intertwining error \(2.23\times10^{-16}\), maximum evolved vector error \(3.98\times10^{-14}\), and maximum direct receiver distance error \(3.47\times10^{-14}\). The independent absolute-time checks in the nominal and stabilization runs agree with the interval solver to within \(1.84\times10^{-14}\) in state norm. The strictly exterior result uses an explicit labelled partial trace. The three outputs replayed byte for byte in Python 3.12.16 with NumPy 2.3.5 and SciPy 1.17.0, with one thread per numerical library. External replication is pending.

~~~sh
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
dest=$(mktemp -d)
python3 -B pilot.py --output "$dest/RESULTS.json"
python3 -B followup.py --output "$dest/FOLLOWUP_RESULTS.json"
python3 -B exterior_records.py --output "$dest/RECEIVER_RESULTS.json"
cmp RESULTS.json "$dest/RESULTS.json"
cmp FOLLOWUP_RESULTS.json "$dest/FOLLOWUP_RESULTS.json"
cmp RECEIVER_RESULTS.json "$dest/RECEIVER_RESULTS.json"
~~~

