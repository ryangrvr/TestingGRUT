# Gravity's mass comes from links that ignore the shear

23 December 2026. The test was [fixed](TEST.md) in commit `010414f1` and scored once. **All eight gates passed.** The answer to the question in its title is no. The growth law cannot supply the motion that gravity needs, and motion was the wrong thing to ask it for.

**Corrected the same day.** The first version blamed the x, y and z labels alone and proposed giving each site its own frame. A check made before any such test showed that this keeps the mass (section 5). The gates and scores are unchanged.

| Question | Answer |
|---|---|
| Does the growth law let the network flow? | **No.** Every link can have at most two partners, ever |
| If every link could change partners, would gravity lose its mass? | **No.** The mass is the same to within 0.3% after more than 99.6% of links have changed |
| Can clever rewiring avoid the cost? | **Not for a sizeable shear.** An optimizer left 91% of it. A very small shear has a narrow way out, in section 3 |
| Can heat move the network? | **Only by dissolving it.** Three-dimensional space is lost first |
| What causes the mass? | Each site keeps one link along each of three directions, however space is sheared |

## 1. The growth law cannot flow

The [native law](../common_clock/THEORY.md) allows a swap only on squares that share no sites, and that list is fixed as the network grows. On four new charts 15% of links lie on such a square and have two possible partners. The other 85% have one. The network can flicker. It cannot flow.

## 2. Free the links, and the mass stays

We then let any link swap with any other of its own direction. Gaps are in units where the wave speed, the spacing and $\hbar$ are one.

| Network | Links kept | Gap of the uniform shear |
|---|---:|---:|
| Pinned, 1,728 sites | 100% | 0.4575 |
| Fully rewired, 216 to 1,728 sites | under 0.4% | 0.4582 to 0.4585 |

The rewired networks are tangles with no trace of a lattice, and the mass has not noticed. The reason is simple. A swap changes whom a link reaches and keeps its label, and the first moments of the wave spectrum depend on the labels alone. The [theorem](TEST.md#2-what-can-be-proved-first) says more. In any wiring that treats x and y alike, a shear cannot lower the average energy. It held in all 400 random cases.

Together with the earlier tests this separates the two suspects.

| | Links stay | Links or sites move |
|---|---|---|
| **Links tied to a direction** | Mass, gap 0.4575 | Mass, gap 0.458 |
| **Links chosen by distance** | No average cost, but [uneven pushes](../gravity_bridge/flowing/REPORT.md) | No cost found |

The rows differ and the columns do not. What matters is how a link is chosen. Motion was needed only to even out the pushes.

## 3. Trying to escape

An optimizer rewired 64 sites for 60,000 steps to make a shear of size one as cheap as it could. In four runs 91% to 92% of the cost was left. For networks without triangles at least half is [proved](TEST.md#2-what-can-be-proved-first) to remain, whatever drives the rewiring, as long as the waves settle faster than the links change. If links change much faster than the waves, the cost is 0.20, a little more than when pinned.

**Two ways out were found.**

- **Doubled links.** If two sites may share several links the cost can be removed and even reversed. Sites then join four times over and space collapses into clumps. The native rule forbids this.
- **Very small shears.** The proved floor covers only sizeable ones. At a shear of 0.05 the optimizer found networks that gain a little, 0.0002 per site. Real gravitational waves are far smaller than that. A network could use this only if rearranging its links cost less than about $2\times10^{-5}$ of the wave's own energy scale at 216 sites, and $6\times10^{-6}$ at 512 ([after.json](after.json), run after the score). The limit falls as the network grows. We think this door is closed in practice. It is not proved shut.

## 4. Heat dissolves space

At the native price, 2 per swap in units of the bath temperature, a freed network loses 98% of its squares. Four steps then reach 379 to 390 sites, where a cubic network has 129. Distance stops meaning anything. At higher prices the network either did the same or stood still. In no case had it moved while more than about a quarter of its squares were whole.

This is a matter of counting. There are vastly more tangled networks than orderly ones, and the excess grows with size. The price that makes three-dimensional space the stable state also makes every swap so rare that nothing moves. Quantum motion without heat avoids this count and was not tested. It would still face section 2.

## 5. Turning the frames does not help

The obvious cure is to stop printing directions and let each site carry its own frame, as general relativity does. We checked this before proposing it ([frames.py](frames.py), [frames.json](frames.json), run after the score).

| Directions of a site's links | Gap, 1,000 sites |
|---|---:|
| Printed, the same everywhere | 0.4575 |
| Turned at random from site to site | 0.478 |
| Turned at random and fully rewired | 0.478 |

The mass gets slightly larger. If $q$ is the metric, a site with one link along each of three perpendicular directions has total stiffness proportional to $\operatorname{tr}q^{-1}$. That sum is the same however the frame is turned, and it rises with any shear at fixed volume.

So the direction itself is not the trouble. The trouble is that the links stay as they are while space is sheared around them. Geometry and network are then two separate things, and the energy depends on how they sit against each other. In the flowing network a link exists because two sites are near. Shear the space and different sites become near, so the links follow.

## 6. What this means for GRUT

The fixed links do two jobs. They are what makes the grown network three-dimensional, and they are what gives gravity its mass. So the program has one problem here and not two.

- **Keep them** and space has three dimensions, but gravity is massive.
- **Let distance choose them** and gravity can be massless, but distance then has to come from somewhere. In the flowing network we supplied it. Without it, earlier work found [other shapes with lower energy](../live_graph_survival/REPORT.md) and branching trees.

The way through is for distance to be read from the links and from nothing else. A uniform shear of space against the network would then have no meaning, so it could not cost anything. Gravity's wave would have to be a wave in the wiring itself. [Kleinert and Zaanen](https://arxiv.org/abs/gr-qc/0307033) reached Einstein's equations at long distance from a crystal whose dislocations have spread everywhere, which is a useful guide. The [ledger](LEDGER.md) lists the other references GRUT still takes from outside.

## 7. Limits

The labels enter through one coupling, the one used in the [first gravity test](../gravity_bridge/REPORT.md). Freeing every square and charging per broken square were our choices. Only a shear along the labels was tested. The network that flows moves in ordinary space that we supplied, so it has not solved the problem either. The B/C verdict stands, with zero confirmed novel predictions. No outside group has repeated this.

[mirror.json](mirror.json) holds the scores, [mirror.py](mirror.py) and [heat.cpp](heat.cpp) the code, and [after.py](after.py) and [frames.py](frames.py) the checks made afterward. [replay.sh](replay.sh) runs everything in under 10 minutes.
