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

## 4. The score

[Raw score](turn_among_moving_links.json). **It survives.**

| At twice the time of writing | Wanted | Found |
|---|---:|---:|
| Same pattern of links | at least 0.8 | **0.87** |
| Comparison, other pair settled | at least 0.9 | **0.9999** |
| Comparison, other pair unsettled | at most −0.9 | **−0.9999** |
| Lost to the fifth way | at most 0.05 | **0.00002** |

*[Looked at after the score](turn_among_moving_links_after.json).* The pattern is lost long before the turn is. After fifteen times as long the same pattern is found in 36 of 100 cases, **but where it is found the turn is still in it,** with −0.86. If the links are twice as restless the turn is blurred after nine times as long, and at four times it is gone after two or three.

*What the test does not show:* why the links should be slow. That is put in.

## 5. Which halves touch?

If links are settled pairs and moves are contacts, one question is left, and it has always been answered by hand. [Three simple answers](links_are_zeros.py), tried on three places in a ring, fail:

- **Only halves that are linked touch.** Then nothing changes. They are settled already.
- **Only the two halves of a place touch.** Then each place settles with itself, and the world falls apart into places that have nothing to do with each other.
- **All givers touch all receivers alike.** Then no shape is better than another.

*So I asked it the other way round.* Nothing outside prefers one half over another. **What laws are there at all that do not know the halves by name?** Not only contacts, but any quantum rule, with as many halves at once as one likes. [Counted exactly](no_names.py) for up to eight halves:

| The world is zero and is made of | Laws | Does order matter? | Can a place change in itself? |
|---|---:|---|---|
| **Halves, and nothing else** | **1** | – | – |
| Halves that sit together in places | 2 to 5 | never | never |
| **Places with a half that gives and a half that receives** | **4 to 16** | **yes** | **yes** |

**The one law in the first line is that nothing happens.** That holds for any number of halves. It follows from a [known theorem](https://arxiv.org/abs/2201.10209) (Schur and Weyl): seen from the names, all the ways to be zero are a single thing that cannot be divided. *We had found this for [the simplest contacts](RECORD_IN_ZERO.md#2-why-just-these-touches): no neighbours, no time. Now it holds for every law there can be.*

In the second line a law can tell places apart from what is not a place. But it cannot tell the two halves of one place apart, and so *how settled they are never changes.* Nothing can be written there.

**Only when a place both gives and receives, and these are two different things, does a zero come to life.** With two such places every turn is allowed.

## 6. What it means

> **Zero that prefers nothing, and is nothing but halves, stands still for ever. It takes places, and it takes giving and receiving.**

*Giving and receiving* is [one of our oldest rules](GIVE.md). We had it because the whole must add up. Here it has a second reason: without the difference between the two nothing could happen at all. *And the arrow on a link is that difference.*

**What this changes in the map:**

- *The two halves of the story are one kind of thing.* Networks are zeros, and their moves are contacts. That no longer has to be put in twice.
- *Places cannot be left out.* I had hoped that they come out of the tones. Something that gathers halves has to be there before anything happens.
- *The three directions of the smallest zero are not the directions of space.* They are the three ways to pair four halves. That takes back a hope from [the page before](ONE_TWO_THREE.md#11-the-contacts-do). The argument about [before and after](ONE_TWO_THREE.md#4-before-and-after) stands as it was, for moves that carry everyone equally far.

**What it does not say:**

1. That such a world becomes a space. The laws of the third line have not been tried on anything large.
2. That it must be halves. With larger pieces, or if something else than zero is kept, the count is different.
3. The second and third line are counted for up to eight halves, not proved for all numbers.
4. The [world of moving links](LETTING_GO.md) does not fall under the first line. There the pattern of links is a thing of its own beside the halves. *Whether it may be that is now a real question,* for if links are settled pairs it is not.
5. Our large cooled worlds are not quantum worlds. They count pictures, and there are more pictures than worlds.

## 7. The next question

The third line is short enough to write down. Two laws in it are the simplest, and their order matters: *how settled each place is within itself,* and *how far all giving halves together are from zero.* Neither knows a name, a neighbour or a distance.

> **What does a world do that has only these two?** Does it write? Do some places come to be nearer to each other than others, though the law knows no near?

**[Answered the same day](GIVING_AND_RECEIVING.md#8-what-it-means): it does not.** *If yes, neighbours would come from nothing but giving and receiving.* If all places stay equally near for ever, then nearness has to be put in, and we would know it.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
