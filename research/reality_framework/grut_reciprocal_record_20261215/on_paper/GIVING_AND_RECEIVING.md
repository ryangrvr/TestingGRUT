# Giving and receiving, and nothing else

28 December 2026. [What a link is](WHAT_A_LINK_IS.md#7-the-next-question) ended with the simplest law that knows no names and can still do something. The reviewer [asked three questions of it](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8159089047). *Does it write? Do some places become nearer to each other? And can the halves alone store who is linked with whom?* Sections 1 to 5 are proofs and exact counts. **Section 6 was frozen and pushed before its tests were run.**

## 1. The law, and the shortcut

There are n places. Each has a half that gives and a half that receives. All of it together is zero.

> H = α A + (b/n) B
> **A:** how unsettled each place is within itself, summed over the places.
> **B:** how far all giving halves together are from zero.

*The second part is divided by n,* so that both parts grow alike with the size of the world. In what follows α is 1, which only sets the clock.

**The reviewer's shortcut is right.** If all places start settled, the whole motion takes place among n/2 + 1 states: those with k places unsettled, k even. I derived the entries by treating the places as n equal things that can each be in four states:

> B(k, k) = [2k(n−k) + 3n − 2k] / 4
> B(k, k+2) = ¼ √[(k+2)(k+3)(n−k)(n−k−1)]

A is k − 3n/4. [Against brute force](giving_and_receiving.py) for two to five places it is right to 15 digits. With this the motion is solved for any size. For α = 0 it is solved by hand, since the giving halves together then have a fixed size S, with S(S+1) as its pitch, and everything repeats.

**This law is known.** It is the [vibron model](https://arxiv.org/abs/1801.10375) of chemistry. There it describes *two atoms and the one distance between them,* with its direction in space. *Remember that for section 7.*

## 2. What no law without names can do

**Who is who never changes.** Let two places change names. A law without names does not notice. So whatever can be asked about names alone, as "would it make a difference if 1 and 2 were exchanged?", has the same answer for ever. *This holds for every law without names, with any number of halves in a place and any number of places at once.* From it follow three things:

1. **From an even start no pair is ever preferred.** That is the reviewer's point, and it holds at every time.
2. **What has been marked stays marked.** The law cannot make a difference between names, and it cannot remove one.
3. **Nobody can learn from outside who belongs to whom.** Let 1 be bound to 2, or else to 3. The two cases differ by a change of names that leaves 4 alone. So place 4 reads the same in both, at all times.

*So relationships last, and cannot be written down anywhere else.*

**And no message lasts that is not already kept by the law.** Take two messages between 1 and 2 that differ only in the sense in which something is on its way, forwards or backwards. Everything the law conserves is equal for both. In a closed world of finite size, whatever one reads that does not itself tell forwards from backwards is then the same for both, on average over long times. *The message can pass. It cannot stay.*

## 3. This law sees no shapes

[Exact, for all 24 networks of links among four places:](shapes_cost_nothing.py) B has the same mean value in every one of them, 3n/4. A only counts how many places are linked to themselves. *The reason is simple.* Two giving halves are never in the same link, and so in a network of links they know nothing of each other.

**So a ring, a set of pairs and a tangle cost the same.** Nothing in this law could prefer a space.

*Besides, with one giving and one receiving half a place has at most two partners.* Such links can form rings and nothing else. A space would need more halves in each place. The proofs of section 2 hold for those as well.

## 4. Where could a changing nearness be?

Put 1 and 2 of section 2 together. *Marks on names are frozen.* A world whose nearness consisted of them would have a map, and on that map nothing could ever move.

> **If the law has no names, a nearness that can change has to be in what the places hold.**

*And that has a price.* If N places are to be told apart by what they hold, each must be able to hold at least N different things. A place with two halves can hold four. With z halves it is 2ᶻ. **So a place can only be somewhere if it is rich enough to hold its where.**

## 5. Can the halves alone store who is linked with whom?

**Yes, but not perfectly.** If places are marked by being *unsettled together,* the cases can be told apart with certainty. If they are marked by *links,* one giving half with one receiving half, the pictures overlap. [The best question](shapes_cost_nothing.py) then names the right partner in

| Possible partners | 2 | 3 | 10 | 100 | 1000 |
|---|---:|---:|---:|---:|---:|
| Chance to be right | 0.984 | 0.971 | 0.921 | 0.825 | 0.776 |

It never falls below 0.75. And by section 2 it is the same at all times. *Whoever draws the links as a picture beside the world gives the answer 1.000, and that is more than the world knows.*

## 6. The tests *(frozen)*

**This section was pushed before its tests were run.** [Program](giving_and_receiving.py). I have looked at 6 to 12 places. *The tests are at 16 and 24, and for the ring at 12 and 16.* Each is done with b = 1, −2 and 4. It is calculated, with no chance in it, up to time 200, and "late" is from 100 to 200.

**Writing.** Places 1 and 2 carry one of two messages that differ only in the motion. All others start settled.
- *"A message passes":* for all other places together the two cases can be told apart by at least 0.2 at some time, in at least five of six worlds. *"No":* below 0.05 in all.
- *"It is kept":* the late mean of what one receiver reads differs by at least 0.05 in at least four of six. *"No":* by at most 0.01 in all.

**Neighbours.** The world starts even and runs until it is most unsettled. Then 1 and 2 are asked if they are unsettled and together zero. After that place 1 is turned a little, and one sees how strongly 2 and 3 answer.
- *"The law makes neighbours":* without the question 2 and 3 answer differently, by more than 0.001. *"No":* by less than a millionth.
- *"A marked partner stays nearer":* if the answer was yes, 2 answers late at least three times as strongly as 3 in at least five of six. If the answer was no, the two are within a factor of 1.5. *That is the control for the question itself.* *"No":* at most 1.5 times in at least five of six.

**Shape.** Four places are linked in a ring, 1 to 2 to 3 to 4 to 1, and all others are settled.
- *"A shape once made is kept":* late, 2 answers at least 1.5 times as strongly as 3, which is opposite, and 3 at least 1.3 times as strongly as a place outside the ring, in at least four of six. *"No":* below 1.2 or below 1.1 in at least four.

*Expected:* it passes, yes. It is kept, no. The law makes neighbours, no. A marked partner stays nearer, yes. The shape I do not know. *A few minutes.*
