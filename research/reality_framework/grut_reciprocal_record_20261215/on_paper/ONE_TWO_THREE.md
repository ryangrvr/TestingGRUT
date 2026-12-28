# One, two, three, and before and after

28 December 2026. [The sound of zero](SOUND_OF_ZERO.md#10-one-two-three) ended with a question. *Does a world that also listens in threes stop at four equal tones, which is what turns need?* The reviewer has [sharpened it](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8146875902). Sections 1 to 5 are on paper. **Section 6 was frozen and pushed before its test was run.**

## 1. The reviewer's condition

It is not enough that from a, b and c one can find a fourth place. The **same move** must be meant, for all at once, and it must do two things:

- *How two places hear each other stays as it was,* if all make the move.
- **It carries every place equally far.**

If the number of equal tones is odd, that cannot be. A move that keeps all distances in an odd number of directions always leaves one direction as it is, or just turns it round. So it cannot carry all places equally far, unless it does nothing. I have checked the proof and the bound for the inexact case, and both hold. *That shuts out three and five.* It lets two, four, six and eight pass, as the reviewer says too.

## 2. Zero already gives us the moves

Where would such moves come from? **We have had them all along.** Every place gives to as many as it receives from. By an old theorem of König's the links of such a world can always be sorted into *moves,* each of which takes every place to exactly one other. Two moves with four contacts, three with six. *So balance, where nothing is left over at any place, is the same as a set of moves.*

On spheres one knows how many independent moves there can be, going smoothly from place to place ([Adams, 1962](https://www.ams.org/bull/1962-68-01/S0002-9904-1962-10693-4/)):

| Equal tones | 2 | 3 | **4** | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Independent moves at most | 1 | 0 | **3** | 0 | 1 | 0 | 7 |

**With two or more independent moves the smallest round world is that of the turns.** Six is out as well, which the first condition did not say.

## 3. What the first worlds did

They did not stop at four. *They fell to two.* A circle obeys all three laws nearly perfectly: its tones go as 1, 4, 9. All its moves run along the same line, so they are not independent, and nothing in the three laws forbids that.

What is it that a circle lacks and turns have? *On a circle it does not matter which move comes first.*

## 4. Before and after

**This is the part I would keep if I had to throw away all the rest of this page.**

Take two moves, u and v, and suppose that it matters which is done first. Then "first u, then v" and "first v, then u" end at different places. *The difference is itself a move.* Call it w. If the same move carries everyone equally far, then w stands **at right angles to u and to v.** For small moves it is one line:

> ⟨w, u⟩ = ⟨[u,v], u⟩ = −⟨v, [u,u]⟩ = 0, and the same for v.

**So if order matters there is a third direction.** Two are not enough, whatever the world looks like, round or not. And the smallest closed world of this kind has exactly three, and it is the turns. *The next one that is not just this one with something added has eight.*

*One can try it with a book.* Tip it forward and then turn it to the side. Then do it the other way round. The two results differ by a turn about the third axis.

*Why should order matter?* Suppose it never did. Then the world would end up the same whichever came first, **and nothing in it could tell what came first.** A world that is to hold its own history in its own state needs moves whose order matters. *And then it needs three directions.* That there is [a before and an after, ahead of any space](THE_WHOLE.md#2-the-story-in-ten-steps), is step 3 of our story. Here it would be the reason for step 6.

**What goes in,** all of it:
1. Moves can be made one after another, they can be undone, and there are small ones.
2. The same move carries everyone equally far.
3. Order matters.

*Each is needed.* Without the third, flat worlds of any dimension will do. Without the second there is a way out in two dimensions, [shift and stretch](order_matters.py): there the order matters, and the difference lies along the shift. **It is the reviewer's condition that closes this door.**

*What is old and what is not.* The right angle is textbook mathematics. I have not found the argument from "what came first" to three dimensions elsewhere. I have searched only briefly.

## 5. The exact worlds

Among [worlds made of finitely many places](exact_worlds.py) I looked for those where the laws for one and three hold exactly:

| World | Places | Contacts | Equal tones | Order matters |
|---|---:|---:|---:|---|
| Circle | any | 4 or 6 | 2 | never |
| Torus, flat space without an edge | any | 4, 6 | 4, 6 | never |
| **Turns** | **24** | 8 | **4** | always |
| **Turns** | **48** | **6** | **4** | always |
| **Turns** | **120** | 12 | **4** | always |

*Corrected while the test ran:* this list was too short. [A wider search](exact_worlds_all.py) finds more in which order matters. **Turns that do not notice a full turn added,** with 12, 24 or 60 places and *nine* equal tones. Eight turns with six contacts and four equal tones. And some small, dense ones that are not turns, for instance one with 20 places and ten contacts, in which 18 tones are alike. So an exact small world in which order matters is not always one of turns. *The argument of section 4 is about small moves, and such worlds have none.* No exact world of turns with a sign has more than 120 places, apart from thin ones that are circles with something added. The law for two holds within 0.01 to 0.05 in all of these, also in the torus. *It is weaker than I thought.*

**The one with six contacts,** as many as [three dimensions ask for](SOUND_OF_ZERO.md#4-how-many-contacts-does-a-place-need), has 48 places. And it is [hard as a crystal](exact_worlds_stay.py): at a restlessness of 0.6 not one link changed in 32,000 moves, where a circle has long become soft. It melts at about 1.2. *48 is also the number of ends of matter in [Where we stop listening](WHERE_WE_STOP.md). I know of no reason why the two should be the same, and I use it for nothing.*

## 6. The test *(frozen)*

**This section was pushed before its test was run.** [Program](one_two_three.py)

*The question that was promised.* Networks in which every link is by chance are cooled in 110,000 moves. Twelve listen in ones, twos and threes: four with 80 places and two moves each, four with 55 and two, four with 55 and three. Six more have a fourth law. *Two moves that can be exchanged without anyone noticing do not count as two.* Three of these have 55 places and two moves, three have 48 and three.

*A world counts as one of turns* if exactly its four lowest tones are alike within 10 percent and the next is at least 1.6 times as high.

- **"Listening in threes stops at four":** at least three quarters of the twelve. *"It does not":* at most one quarter.
- **"If order matters they find the turns":** at least three quarters of the six. *"They do not":* at most one quarter.

*Expected* from pilots: **twice no.** They fall to two, or get stuck at three. Where order must matter they cheat, with a circle that has a few kinks in it. *Five minutes.*

## 7. The score

[Raw score](one_two_three.json). **Listening in threes stops at four: no. If order matters they find the turns: no.**

| Equal tones, at the clearest jump | Worlds |
|---|---|
| Three laws, 80 places | 4, 4, 4, 4 |
| Three laws, 55 places, two moves | 1, 3, 3, 4 |
| Three laws, 55 places, three moves | 2, 2, 3, 4 |
| With order, 55 and 48 places | 1, 2, 2, and 2, 2, 2 |

One of twelve passed the rule, and three quarters were needed. *Where order must matter they cheat,* as expected, with slightly kinked circles. One is not even in one piece.

**But I had expected the wrong thing at 80 places.** There all four have four tones, and none has five. They fail the rule because the four are not equal enough: apart by 6, 10, 14 and 23 percent. Under the law for pairs alone 12 of 16 worlds of that size had five.

*Is it a torus?* That has four equal tones too, and it even passes the exam. [But one of the nine products is missing](torus_or_turns.py) on a torus. Here the weakest is 0.58 to 0.76 of the others, as in a real solid. The exam gives 0.60 to 0.72, where a real solid has 0.61 and a network 0.35. **So these four lie as turns do.** *That was seen after the score and proves nothing yet.*

## 8. A second test: does it stay at four? *(frozen)*

**This section was pushed before its test was run.** [Program](stays_at_four.py). *I have not looked at any world of 120 places.*

*What is done.* The same worlds with two moves and new seeds. At 120 places six with the law of three and four without it, at 80 places eight with it.

*A world counts as one of turns* if exactly four tones are alike within 30 percent, the next is at least 1.4 times as high, the weakest of the nine products is at least half of the others, and the exam is at least half way from networks to real solids of that size.

- **At 80, "three shuts out five":** at least six of the eight are worlds of turns, and at most one has five tones or more. *"It does not":* four or more have five, or at most two are worlds of turns.
- **At 120, "it stays at four":** at least five of six are worlds of turns. *"It does not":* at most two. *Nothing is said* if three of the four without the law of three are too.

*Expected:* yes at 80. At 120 I do not know. The theorem of section 2 says four or eight for two independent moves. But it speaks of smooth worlds, and these are rough. *If they go on to five or six, this road ends.*
