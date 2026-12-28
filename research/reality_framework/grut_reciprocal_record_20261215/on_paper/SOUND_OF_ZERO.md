# The sound of zero

28 December 2026. [What a place holds](WHAT_A_PLACE_HOLDS.md#8-where-that-leaves-us) ended with a question: *why should a world hear all turns, each as often as it can be told?* The reviewer has [found a route](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8143499316) from the split zero to that list, and [an objection](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8143533768) to our worlds. Sections 1 to 6 say what follows, and what of ours was wrong. **Section 7 was frozen and pushed before its test was run.**

## 1. The reviewer's route

Take two halves that together are zero. Let one of them take two ways at once, on which it is turned differently, and see if it comes back the same. The chance is (1 + x)/2, where x says how alike the two turns are, from 1 to −1. Do that m times. Then **take one comparison away,** and ask what is lost of each kind of turn:

> 1 − a(m−1, k) / a(m, k) = k(k+2) / m(m+2)

*That is our whole list of pitches,* from comparing alone. I have [checked it from the bare integrals](sound_facts.py), without their formulas, to 13 digits, and it can be seen in one line: (m−k)(m+k+2) = m(m+2) − k(k+2). **To forget one comparison is one step of a wandering turn, exactly.** And whoever has compared m times cannot hear any pitch above the m-th.

## 2. What I had wrong: no preference is not enough

I had hoped that the list is what one hears if nothing is preferred. *It is not.* A turn that jumps to anywhere prefers nothing either, and then every pitch is lost equally fast. That is the sound of a network.

**What is missing is one thing: no jumps.** If a turn changes little by little, and no way of turning is preferred, only one list is possible, k(k+2), whatever the single steps look like. ([Known](https://www.ams.org/tran/1956-081-02/S0002-9947-1956-0079232-9/) in essence since Hunt, 1956.) [Three very different kinds of step](sound_facts.py):

| Pitches over the first | k = 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|
| **The list** | **2.67** | **5** | **8** | **11.67** |
| Small steps, three kinds | 2.67 | 4.99 to 5.00 | 7.99 to 8.00 | 11.64 to 11.66 |
| A jump to anywhere | 1 | 1 | 1 | 1 |

*So the sentence becomes: nothing is preferred, and nothing jumps.* The second half resembles something we had, [that something is always on its way](THE_WHOLE.md#2-the-story-in-ten-steps). That is a likeness and not a proof.

## 3. Who does the comparing?

The reviewer asks if anything inside can tell a turn from the same turn with a full one added. *Half of a pair can, as soon as there is a ring.* [Exactly](sound_facts.py), for one half that goes round a ring of four:

- **It stays and goes round at once.** That is what a quantum thing does. The chance to be found together again is (1 + x)/2, *which is the reviewer's comparison.*
- **A full turn on the way changes its energy,** from −2.000 to −1.414. On an open line it changes nothing. A *whole* one, in place of a half, never notices.

So it needs three things: a half, a ring, and being on the way. [Going round](GOING_ROUND.md) has the last two. *But the links must carry turns, and in our worlds of moving links they carry an arrow only.* That is still to be put in.

## 4. How many contacts does a place need?

The reviewer showed that a world where each place has four contacts cannot have the full list of turns. I asked how many it would need. The unevenness of the pitches is at least one over the number of contacts, and for the full list on a sphere of d dimensions that gives **at least d(d+4)/4:**

| | Phases | Directions | **Turns** | Four dimensions |
|---|---:|---:|---:|---:|
| At least | 1.25 | 3 | **5.25** | 8 |
| **If each gives as much as it receives** | **2** | **4** | **6** | **8** |

*Twice the number of dimensions, each time.* From five on it is more. All our worlds had four. That was enough for directions, which did well, and too few for turns, which did not. With six the worlds of turns [reach the distances](six_contacts.py) of a real solid, 1.01 of the way against 0.77. *This was looked at once and not frozen.*

## 5. What else I had wrong: they do not hold a turn yet

The reviewer also gave an exam. On the sphere of all turns the products of the four lowest tones, two by two, are the next nine tones. *Is it so here?* 1 is all. (It asks if places lie as on that sphere. It does not ask if what they hold can be combined as turns can.)

| [At 140 places](six_contacts.py) | Grown | A real solid | A network |
|---|---:|---:|---:|
| Turns, four contacts | 0.41 | 0.65 | 0.29 |
| Turns, six contacts | 0.38 | 0.80 | 0.21 |
| Directions, four contacts | 0.67 | 0.85 | 0.15 |

**So "every place holds a turn" was too much said.** They hold something with the right distances. It does not lie as turns do. And it is not that they are stuck. A real space of turns, put under the same law, [comes down](six_contacts.py) from 0.76 to 0.41 and stays there, and a grown one is at 0.40. *The law does not ask for more.* The section on [what a place holds](WHAT_A_PLACE_HOLDS.md#6-what-it-means) is corrected.

## 6. Listening in pairs

Why does it not ask for more? *Because it listens to each place alone, and a comparison is always between two.* So the law needs its second half:

> **Every place hears the same.**
> **Two pairs that hear each other alike at one pitch do so at every pitch.**

There is no list in it, no turn, and no dimension. A mathematician would say that all equal pairs are alike, and [Wang](https://en.wikipedia.org/wiki/Hsien_Chung_Wang) found in 1952 which smooth closed spaces are like that: *the round ones,* spheres and their nearest kin.

In the pilots a network without any space was cooled slowly under it. **And its lowest tones came to lie exactly together, by themselves,** two or three or four of them, and then nothing for a long way: 0.99, 0.99, 1.01, 1.01, and then 2.19. Two is a circle, three is a sphere, and four are needed for a turn.

*I did not believe it,* since a world in clumps would do the same. Three clumps have two such tones, and five have four. But then the places would sit on a few spots, and [they do not](round_worlds.py). Pairs at nearly the same spot: 15 percent with two alike (a circle has 17, clumps 33), 9 with three (7 and 25), 6 or 7 with four (3 and 20). *The last ones are a little lumpy.*

Worlds that are **grown** from a few places under this law went elsewhere, all seven that were tried: into two halves, a yes or a no. *[Looked at again](round_worlds_grown.py) while the test ran:* the halves have 40 and 40 places, or 39 and 41, with 8 of 160 links between them. Without the list of turns grown worlds came apart altogether.

## 7. The test *(frozen)*

**This section was pushed before its test was run.** [Program](round_worlds.py)

*What is done.* 28 networks, every link by chance, each place with four contacts, are cooled in 150,000 moves. Twelve have the law for places and pairs and nothing else, eight at 55 places and four at 80. Eight have the list of turns in addition. Eight have the law for places only, four of them with the list.

*A world is called round* if its lowest tones, at least two, are alike within 10 percent, the next is at least 1.6 times as high, and the share of pairs at nearly the same spot is closer to that of a sphere than to that of clumps.

- **"Worlds become round by themselves":** at least three quarters of the twelve with the law for pairs are round, and at most one quarter of the eight without it. *"They do not":* at most one quarter of the twelve.
- **"They choose turns":** among the round ones of the twelve at least three quarters have four tones alike. *"They do not":* at most half.

*Expected:* they become round, and they do **not** choose turns. *Six minutes.*

## 8. The score

[Raw score](round_worlds.json). **Worlds become round by themselves: yes. They choose turns: no.**

| | Worlds | Round | Tones alike |
|---|---:|---:|---|
| **Law for places and pairs, no list,** 55 places | 8 | **8** | 2, 2, 3, 3, 3, 3, 3, 4 |
| **The same,** 80 places | 4 | **4** | 4, 4, 5, 5 |
| With the list of turns as well, 55 places | 8 | 8 | 2, and seven times 3 |
| **Law for places only,** with or without the list | 8 | **0** | |

*Looked at after the score* ([numbers](round_worlds_more.json)): twelve more at 80 places, all of them round. **Ten have five tones alike and two have four.** So it is four in 4 of 16. The number grows with the world, and it does not stop at four.

*And the exam of section 5,* for the four worlds that did find four: **0.65, 0.64, 0.56 and 0.50.** Real solids of that size have 0.64, between 0.55 and 0.69. Networks have 0.35, between 0.33 and 0.38. **So where there are four, the places do lie as on the sphere of turns,** nearly as well as in a real solid. Under the law for places alone they did not, even with the list.

## 9. What it means

**Roundness does not have to be put in.** It follows from listening in pairs. The links are by chance, nothing says what a space is, and out of it comes a world in which no direction is better than another, to within 5 percent. *That is the "no preference" of step 1, and here it is a result and not a wish.*

**Three dimensions do not follow from it.** The list of turns did not help either: with it seven of eight had three tones, which is a sphere of two dimensions. *This is the plain failure of the day.*

**And it is not yet a space.** Only its lowest tones are round. At 80 places the steps from place to place are only 0.2 to 0.4 of the way from a network to a real solid. In that respect the worlds of [the page before](WHAT_A_PLACE_HOLDS.md) were better.

## 10. One, two, three

There is an order in this, and I only saw it at the end:

| Who listens | The law | What it leaves |
|---|---|---|
| **One** place | Every place hears the same | Any even world, networks too |
| **Two** places | Alike pairs are alike at every pitch | Round worlds, of any dimension |
| **Three** places | *From a to b as from c to **a fourth*** | **Only a yes or no, a circle, or turns** |

The third line has not been tried. *But it is what makes a turn a turn.* One can take the turn that leads from a to b and do the same one from c. Then one must arrive at some place. On a sphere with three or with five tones no such rule exists that is smooth, can be undone and holds everywhere. It exists for one tone, the yes or no, for two, the circle, and for four, the turns. [That theorem](https://arxiv.org/abs/1612.06373) was already in [the table](WHAT_A_PLACE_HOLDS.md#6-what-it-means) that ends at three dimensions.

It is also near to what the reviewer's comparison does, *one turn and then another.* In a world of links it would be a **ring of four:** a, b, the fourth, c.

**So the next question can be tested:**

> *Does a world that also listens in threes stop at four tones?*

If yes, the three dimensions come from one, two, three, and from nothing else. *If it goes on to five, this road ends, and I will say so.* **[Tested the same day](ONE_TWO_THREE.md#10-this-road-ends-here): this road ends.** Something better was found beside it.

## 11. What has to be put in now

- That one hears at all, at some heights of pitch, and that like is compared with like.
- That nothing jumps.
- For the reviewer's route: that links carry turns, and that a half goes round.
- *And still:* the forces, a quiet beginning, and quantum rules for the whole. These worlds are cooled, they do not live in time.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
