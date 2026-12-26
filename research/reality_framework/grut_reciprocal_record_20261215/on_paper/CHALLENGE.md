# An outside challenge, checked

26 December 2026. The owner of the program put the last pages to another AI and asked it to attack them. It answered with claims that can be checked. **Section 1 was frozen and pushed before the test in it was run.** The rest is checked against the papers and on paper.

## 1. The third way: size matters at no place, and one clock for all

**The claim.** The law with an equation at every place [leaves one state](MINUS.md#5-the-score), because equations at neighbouring places produce new ones that kill it. If size is made irrelevant *at every place*, with one equation for the whole world, the number of states grows instead of falling to one. This is the idea of [shape dynamics](https://arxiv.org/abs/1010.2481), carried over to our spaces.

**In our spaces it reads:** the state does not change when a blank place is written into a cell or sealed. On top of that comes one equation for the whole.

**The test.** All spaces of at most 7 and 8 sites with every set of ties, exactly. How many states are left (a) with size irrelevant everywhere and nothing else, (b) with one equation for the whole and nothing else, for three choices of signs, (c) with both. And (d): if size is irrelevant everywhere now, is it still so after one step of the rest of the law? If not, the condition does not last, and cannot be imposed.

**What I expect.** (a) and (b) leave many, for every choice of signs, because there are fewer equations than unknowns. That is no achievement. (c) leaves one or very few. (d) fails for nearly all pairs of spaces, because a place written into a cell takes away steps that were possible before.

**The rule.** The third way is **open** for our law if (c) leaves more than one at 8 sites and (d) holds for all pairs. It is **closed for the law as it stands** if (d) fails, whatever (c) says.

*Everything below was written after the score.*

## 2. The score of the third way

[Raw score](challenge.json). **Closed for the law as it stands.** The condition does not last a single step: of 1,426 pairs of spaces that differ only by a blank place written into a cell, the rest of the law treats *every one* differently.

| States left | 7 sites | 8 sites |
|---|---:|---:|
| One equation for the whole, nothing else | 10 of 10 | |
| Size irrelevant everywhere, nothing else | 10 of 10 | 146 kinds of space, all free |
| **Both** | **1 of 10**, for all three choices of signs | **1 of 146**, for the first choice |

The number of *kinds* of space does grow, 10, 146, 10,773. But with the one equation added, a single state is left. So the claim that the states grow does not hold here.

*What went differently from the plan.* My program was too slow at 8 sites. I stopped it and [solved the same equations faster](challenge_fast.py), after checking that both agree at 7. Two choices of sign were not counted at 8 sites. The verdict does not depend on them.

## 3. The other claims

| Claim | Checked |
|---|---|
| Reconnecting keeps the volume, so size and shape split cleanly | **No.** It turns two cells into three. It keeps the number of places and not of cells |
| Giving the minus only to writing and sealing frees the law | **No.** It was in the list of [MINUS.md](MINUS.md#5-the-score): one state |
| One state is left because neighbouring equations clash, each clash taking two states away | **No.** What two equations give together is already nothing on any state that solves both. Only the count matters. For the laws without a minus, one state is [proved](MINUS.md#2-on-paper) |
| The first pair step has enough energy to grow as t², so the size problem is gone | **No.** Growth as t² *is* the size problem. The seen world needs t³. And there is no wall to climb: the law gives 1 + t²/2 from the first moment |
| The shared clock survives if a certain number is within 10⁻⁵ of 1 | **No.** That bound is for another version of the theory. For this one the review finds [10⁻⁶¹](https://arxiv.org/abs/1010.3218), and says that the theory then breaks down at far too low an energy. [Later work](https://arxiv.org/abs/1109.2609) sees a way out. It is open, and there is no window at 10⁻⁵ |
| Cells keep the streams of clock matter from crossing | **No.** By its own formula the pressure stands for speeds of 3 × 10⁻⁴⁰ of light. A galaxy needs about 7 × 10⁻⁴. The papers [disagree](https://arxiv.org/abs/0906.3046) on [whether streams cross](https://arxiv.org/abs/0906.5069) |
| The sphere is not needed for the clock argument | **Yes.** Any closed shape will do |
| Clock matter would not explain why the galaxy scale rises | **Yes** |
| Cancelling possibilities do not follow from our primitives | **Partly.** See section 5 |

## 4. The shared clock is not the dark matter, in our law

I had [leaned towards this branch](MINUS.md#6-what-this-says), because data could prove it wrong. Three things do, before any data. The first two are ours.

- **It does not clump.** Let each region grow by the law for size alone. Its clock energy for each cell falls to 2/t², *whatever it began with*. So a region with more of it does not stay denser. The contrast dies away as 1/t. In Einstein's theory a denser region stops growing and falls together, because of a term for curvature that our law does not have.
- **There is far too little.** For a world begun as one cell, the chance that its clock energy is more than E is (1 + 2E)·e^(−2E). So it is about one unit, and a unit is at most the Planck energy if cells are not smaller than the Planck length. The dark matter we can see weighs 3.7 × 10⁶¹ times that.
- **What would mend the size of the world would thin it out.** The authors of the general idea say themselves that a [proof of inflation would rule it out](https://arxiv.org/abs/2405.06374).

**So as dark matter in GRUT it is ruled out, for the law as it stands.** The general idea, in others' theories, is not.

## 5. Where cancelling possibilities come from

Let the state of the world be a list of numbers, one for each arrangement. Say it changes gradually, and evenly in the numbers. **A closed world has no outside to lose anything to.** So let there be a total that is kept, the sum of their sizes, each raised to some power p.

> *If p is not 2, nothing can change at all. If p is 2, the change is a rotation, and numbers must be able to go below zero.*

*Proof.* The change is ẋ = Gx. Start with one number at 1 and another at s. The total stays the same only if Gᵢⱼ·s + Gⱼᵢ·s^(p−1) = 0 for every s. If p is not 2 the two terms cannot cancel for every s, so both are nothing. If p is 2, Gᵢⱼ = −Gⱼᵢ. ∎

- **Chances fail here.** They keep their plain sum, but only forwards. Run back, they go below zero. A law of chances that can be run back only swaps arrangements.
- **That hits our own laws.** "Every step can be undone" is not the same as "nothing is lost". Our laws of chance forget how the world began. In a closed world there is nowhere for that to go. By our own principle they cannot be the last word.
- **Why two numbers each, as in quantum theory.** Our steps count as much as their reverse. Then Gᵢⱼ = Gⱼᵢ, and with the line above both are nothing. The way out is to let each arrangement carry two numbers that turn into each other. That is what complex amplitudes are.

**What is still put in:** that the change is gradual, that it is even in the numbers, and that some such total is kept. What is no longer put in: the square, the minus signs, and the pairs. The first part is [known](https://arxiv.org/abs/quant-ph/0401062). Line 12 of the [ledger](../no_outside_mirror/LEDGER.md) gets shorter by this and does not leave.

## 6. What I take over from it

**The instinct behind the third way is right, and it is closer to our principle than what I did.** A blank place holds no record. So nobody inside can count the blanks, and size should not matter *at any place*. I had asked for an energy of nothing at every place instead.

- **A law for kinds of space exists.** Put together all spaces that differ only by blank places in cells. Every kind then has exactly one smallest space, every step can be undone, and all are reached from blank ([checked](kinds.py), 10,773 of 10,773 at 8 sites). There, size matters nowhere, and it stays so.
- **But it is too weak.** Ordinary space has no blank places in cells at all, and neither have our spaces with 24 or 32 kinds. Only crumpled space has them, 30 to 47% of its places, and it stays crumpled without them.
- **And the full step goes too far.** If neither the number of blanks nor their arrangement can be seen, only what is held is left. Held things form trees, and in space all trees that are joined up alike can be turned into each other. Nothing of shape remains.

**So for shape without size, what is held must be able to close loops.** Loops can be knotted and linked, and that cannot be undone by moving blanks about. It is also special to three dimensions: in four, every loop comes undone. The loose-end law forbids loops. **That is where a different law has to begin,** and [the first one is here](GIVE.md).

No line of the ledger leaves. B/C stands, with zero confirmed novel predictions.
