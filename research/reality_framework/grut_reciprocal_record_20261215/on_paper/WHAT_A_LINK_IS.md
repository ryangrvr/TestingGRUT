# What a link is

28 December 2026. [One, two, three](ONE_TWO_THREE.md#11-the-contacts-do) ended with turns that the contacts of the smallest zero make, and asked for links that carry them. The reviewer [looked first at what we already have](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8158196024) and found one in the first record. Sections 1 and 2 are on paper. **Section 3 was frozen and pushed before its test was run.**

## 1. Twice the time of the first write

[The first record](RECORD_IN_ZERO.md) is written by six halves with five touches. The reviewer asked what happens if one waits as long again.

- **The receiver is back as it was.** Nothing is left written there.
- **But a sign has changed,** in just one case: if *both* outer pairs are unsettled. In the other three nothing has changed.

I have [rebuilt it](twice_the_time.py) in my own way, and it is exact, down to the last digit a computer has. The six halves fall into two groups of three. Each group is a yes or no, like the smallest zero with its four halves. Together these make four of the five ways to be zero. The fifth is visited on the way, for at most a ninth of the time's weight, and is empty again at the end.

**So writing and turning are one motion.** Half way it has written. All the way it has turned. *Whether it is a record or a turn is a question of when one looks.*

## 2. What turns, and into what

The reviewer warns, rightly, that these turns are not turns in space. *A zero does not notice being turned in space.* What is it then that turns?

**Who belongs to whom.** Four halves can be paired in three ways: 12 with 34, 13 with 24, 14 with 23. These are the three directions that stand at 120 degrees to each other. A contact between 2 and 3, held for the right time, takes the first pairing into the second, [with certainty](twice_the_time.py).

Now look at our large worlds. There every link has an arrow, and the one thing that happens is that **two links exchange partners.** *I had put that in by hand.* [Exact, for all networks of two, three and four links:](links_are_zeros.py)

> **A network of links with arrows is a zero.** Each link is a pair that is zero. The arrow is the order within the pair.
> **One contact between two ends is the exchange of partners.** If the ends are linked, it changes nothing. If not, they become linked, and the two they leave become linked too, with weight ½.

*This rule is [known physics](https://arxiv.org/abs/cond-mat/0509558),* under the name of valence bonds. **What it does here is to join our two halves of the story.** On one side were contacts and zeros, on the other networks, tones and space. [I had called that the hole in the middle.](THE_WHOLE.md#8-the-directors-notes) *They are the same thing.* Every large world we have grown was a zero all along, and every move in it was a contact.

Three things follow, all exact:

- **Balance is no extra rule.** A contact between a giving and a receiving half never changes how much a place gives and receives.
- **How alike two worlds are can be counted.** Lay one over the other, and rings appear. Each link more than one per ring costs a factor of two. One exchange makes one ring of four, and a likeness of ½.
- **There are fewer worlds than pictures.** Four links can be laid in 24 ways, but only 14 are really different. The rest are mixtures of those. *Our cooled worlds counted every picture as a world of its own,* and that is not right in the quantum world.

**So the answer to the question that matters:** *yes, the turns inside a zero become relationships.* They change who is linked with whom. **But they are not directions of space.** At the end of the last page I had left that open. In our worlds the three directions of the smallest zero are three ways to pair, and the three of space must come from elsewhere.

## 3. Does the turn survive when the links move? *(frozen)*

**This section was pushed before its test was run.** [Program](turn_among_moving_links.py)

*The test is the reviewer's.* In section 1 the five touches stay where they are. In [the world of moving links](LETTING_GO.md) they do not. The first record is put into that world with nothing changed, neither the strength of the touches nor the time. Which pairs are the outer ones is read from the links alone. At twice the time of writing:

- **"It survives":** the pattern of links is the same with a chance of at least 0.8, the comparison gives at most −0.9 if the other pair is unsettled and at least 0.9 if it is settled, and no more than 0.05 is lost to the fifth way.
- *"It does not":* the chance is below 0.5, or the comparison is above −0.5 where it should be −1.

*Expected:* it survives, since the links are slow there. *One run, about a minute.*
