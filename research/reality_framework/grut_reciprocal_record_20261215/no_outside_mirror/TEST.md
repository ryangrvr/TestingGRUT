# Can the growth law supply the motion that gravity needs?

23 December 2026. Fixed before the scored run. Development used other seeds and smaller sizes and is listed at the end.

A network that [flows](../gravity_bridge/flowing/REPORT.md) and [holds itself together](../gravity_bridge/self_bound/REPORT.md) gave the tensor wave no measurable mass. Its motion was supplied, and so was the ordinary space its sites moved in. In the grown networks there is no such space. The only motion is a change of partners. So the question is whether changing partners can do the same job, with no new constants.

## 1. The idea behind the test

A face cannot see itself without a mirror. A closed universe has no outside mirror. If everything in it were stretched alike, nothing inside could tell. We call this **no outside mirror**. For the tensor wave it says that a uniform shear costs nothing, which is what having no mass means.

This is background independence, an old idea in physics. We use it as a test of GRUT's own rules. It was raised during development, after the numbers in section 5 were known, so it is not a prediction of them.

A rule breaks the principle if it carries a reference from outside. GRUT's links do. Each one is labelled x, y or z when it is made. A partner swap changes whom a link reaches and keeps its label. The waves feel a shear through the labels.

## 2. What can be proved first

Let a network be any wiring $G$ of links with labels $a=x,y,z$ and graph Laplacians $L_a$. A shear multiplies the links of each label by $e^{s_a}$, and the two tensor waves have zero-point energy $f_G(s)=\frac1N\operatorname{tr}\sqrt{\sum_a e^{s_a}L_a}$ per site.

**Theorem.** For every wiring, $\ln f_G$ is convex in $s$.

*Proof.* Write $M(s)=\sum_a e^{s_a}L_a$ and let $A\#B$ be the geometric mean of positive matrices. Since $(e^{s}L)\#(e^{u}L)=e^{(s+u)/2}L$ and the mean is superadditive, $M(\tfrac{s+u}2)\le M(s)\#M(u)$. The eigenvalues of $A\#B$ are log-majorized by those of $(A^{1/2}BA^{1/2})^{1/2}$, so Hölder's inequality gives $\operatorname{tr}M(\tfrac{s+u}2)^{1/2}\le[\operatorname{tr}M(s)^{1/2}\operatorname{tr}M(u)^{1/2}]^{1/2}$. ∎

So if a collection of wirings treats x and y alike, no shear of x against y can lower the average energy. A network could still try to rewire in response to the shear. That is what the hunt and the floor below are for.

**Floor.** Call a network plain if no two sites share two links and no link returns to its own site. The native growth rule enforces this by refusing a second copy of a relationship. In every plain network the first three moments of the wave spectrum depend on the labels alone. Without triangles the fourth does too. This bounds $f_G(t)-f_G(0)$ from below for all such networks at once. It applies when the waves settle faster than the links change, whatever drives the change. In the opposite limit each site sees the average of many partners, and the cost at $t=1$ is $\sqrt{2\sum_a e^{s_a}}-\sqrt6=0.20$.

**Heat.** There are $(N!)^3/N!$ ways to wire $N$ sites, an entropy of $2(\ln N-1)$ per site. A cubic network has almost none. If a broken square costs $J$ in units of the bath temperature, a cubic network has at most $3J$ to gain per site. It is the stable state only if $J\ge\tfrac23(\ln N-1)$. One swap breaks seven squares, so at that price the whole network has about $6N(e/N)^{14/3}$ swaps, which is less than one in a billion networks of 1,728 sites. Heat strong enough to move the network dissolves it. [Chen and Plotkin](https://arxiv.org/abs/1210.3372) made the general point for graph models, that the transition temperature falls to zero as the graph grows.

## 3. What is run

- **Native law.** Four new charts of 4,096 sites from the [common-clock growth code](../common_clock/THEORY.md).
- **Rewiring.** Cubic networks of side 6, 8, 10 and 12 before and after 30 random swaps per site. A swap exchanges the far ends of two links with one label. Swaps that would double a link are refused.
- **Hunt.** On 64 sites an optimizer rewires for 60,000 steps to make the shear as cheap as possible. Four hunts keep the network plain. Two may double links.
- **Heat.** Networks of 1,728 and 4,096 sites with local swaps for 4,096 sweeps at seven prices. The native price of 2 per swap is $J=2/7$. Freeing every square and charging per broken square are choices made here, because the native rule does neither.

## 4. Gates

| Gate | Passes if | Expected |
|---|---|---|
| growth_law_cannot_flow | No link in the native charts can ever have more than two partners, and no site is in two swappable squares | Pass |
| theorem_holds | No violation of convexity beyond $10^{-9}$ in 400 random cases | Pass |
| **rewiring_leaves_the_mass** | With at most 2% of links kept, the shear cost at $t=0.25$ and 1 stays within 3% of the pinned value at all sizes | Pass |
| **hunter_fails** | At least half of the pinned cost is left in all four plain hunts | Pass |
| proved_floor | The floor is at least 0.08 at $t=1$ without triangles and 0.15 at $t=1.5$ for every plain network | Pass |
| doubling_is_the_loophole | With doubled links allowed the hunter removes the whole cost, by joining some sites at least three times over | Pass |
| native_price_dissolves_space | At the native price at least 90% of squares end up broken, and four steps reach at least 250 sites instead of 129 | Pass |
| heat_never_gives_flowing_space | Whenever fewer than half the links are kept, at least a quarter of the squares are broken | Pass, not certain at the prices where the network melts slowly |

If the two bold gates pass, motion was the wrong thing to ask of growth. The labels are what gives gravity its mass, and no amount of rewiring repairs that.

## 5. Development

At sides 4 and 6 rewiring left the cost at 0.178 to 0.179, against 0.175 and 0.178 pinned. Hunts of 25,000 steps left 0.160 and 0.162 of 0.175. One with doubled links reached $-0.37$ with sites joined four times over. The floor came out at 0.090 for $t=1$. At $J=2/7$ a network of 1,728 sites ended with 98% of its squares broken, and at $J=1$ it held for about 1,000 sweeps and then dissolved. At $J=2$ it did not move. Up to that point the plan had been to test whether swaps make the network flow.

`python mirror.py scratch run`, then `python mirror.py scratch score`.
