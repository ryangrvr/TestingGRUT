# Is it one film?

28 December 2026. [The map of the whole](THE_WHOLE.md#8-the-directors-notes) has a hole in the middle. In one half things happen and there is no space. In the other there is a space and nothing happens. *Here both are put into one world.* Sections 1 to 3 say what it is and what the pilots showed. **Section 4 was frozen and pushed before its test was run.**

## 1. The world

- **Places and links.** Links carry an arrow, as in [the reviewer's world](LETTING_GO.md#1-the-world-of-moving-links). *Every place gives to two and receives from two,* so it adds up to nothing. That is [our old rule](GIVE.md).
- **The links move.** Two links near each other change partners, and the balance of every place stays.
- **One law.** [Every place hears the same music](HEAR_ALIKE.md), and on average as loud as in the kind of space whose music was given. A move that goes against it is rare. *Nothing is said about distance, dimension or neighbours.*
- **It grows.** A new place comes to lie between two links.
- **It carries something.** The first ten places have a direction. **Every new place is born without one.** All places follow their neighbours, but are restless. The links go on moving all the time.

## 2. Two things the pilots taught

**The rule alone is not enough.** I had written that "every place hears the same" might make a space out of moving links. *It does not.* It makes a network in which all places are alike. It takes the music as well, the list of how loud each pitch is. That list is [still put in](THE_WHOLE.md#9-what-has-to-be-put-in-all-of-it).

**A world must grow everywhere to remember its beginning.** A small world forgets fast, a large one slowly. The time it takes goes up in step with its size. So there is a race between growing and forgetting, and it can be worked out:

| How it grows | What is left of the first direction |
|---|---|
| One place in every round | It goes on fading for ever |
| **Every place can bud,** so the larger the faster | **Fades at first, and then no more** |

*In the first case the losses add up without end, in the second they add up to something finite.* Cosmologists say that our own world began by growing everywhere at once. Here is a reason why a world that remembers would have to.

## 3. Three questions

1. Does it become a space?
2. Does it write? *Is the direction of the first ten found in the places that came later and were born blank?*
3. Does it keep what is written, while its links go on moving?

## 4. The test *(frozen)*

**This section was pushed before its test was run.** [Test](one_film.py)

*What is done.* Worlds grow from 10 to 160 places. Four with the music of solids and four with that of sheets, budding everywhere. For comparison, three each: growing one by one, with the rule but without the music, and with no law at all.

*Rule,* at 160 places, on average:
- **It becomes a space:** its places are at least half of the way from a network to a real space of that kind in distance, for both kinds of music, and less than a fifth of the way without the music and without a law. *It does not:* less than a quarter of the way for both.
- **It writes:** the places born blank point along the first direction by at least 0.3, where 1 is all and 0 is nothing, and at least twice as much as when growing one by one. *It does not:* less than 0.1.
- **It keeps:** the time to lose half of what it holds is between 0.67 and 1.5 of that in a real space with fixed links, for both kinds, and at least 1.8 times as long as at 40 places. *It does not:* less than 0.4 for both.

**"One film":** three times yes, in the same worlds. **"Two films":** it does not become a space. Else "not decided".

*Expected,* from pilots with 96 and 128 places: one film. Space 0.6 and 0.8 of the way. Writing 0.4 to 0.5 against 0.15 to 0.2. Keeping near 1. *It can say no:* the way to a space may stop half way as the world grows, and at 160 I have not looked. *Some minutes.*

## 5. The score

[Raw score](one_film.json). **One film.** Three times yes, in the same worlds.

| At 160 places | Solid music | Sheet music | The rule without music | No law |
|---|---:|---:|---:|---:|
| **1. How far from a network to a real space** | **0.63** | **0.83** | −0.05 | 0.00 |
| Dimension, from 40 to 160 places | **2.8** | **2.1** | 3.8 | 3.8 |
| *The same for real ones* | *2.7* | *2.1* | | |
| **2. First direction found in places born blank** | **0.41** | **0.43** | 0.39 | 0.45 |
| *Growing one by one instead* | *0.04* | | | |
| **3. Rounds it keeps what it holds** | **80** | **45** | 114 | 93 |
| *A real space with fixed links* | *96* | *52* | | |

*[Looked at after the score](one_film_after.py):* four more worlds, grown to 256 places. They are still 0.64 and 0.69 of the way for solids, 0.80 and 0.83 for sheets. They keep what they hold for 138 and 145 rounds as solids, and for 47 and 41 as sheets.

**So a world of links that move and carry arrows can make its own space, write into places that were born blank, and keep what it wrote, all at once.** Its links never stop moving, and nobody tells it what is near what. *Which space it becomes is decided by the music.* And the space decides how long it remembers.

## 6. What the verdict does not say

*This part matters as much as the score.*

1. **The second and third yes do not need the first.** Look at the two columns on the right. A plain network writes just as well and keeps even longer. **So in this world space is there, and memory is there, but memory does not need the space.** The [reasons for three dimensions](LASTING_FACT.md#6-two-reasons-for-three) say that it should, as soon as each place can reach only what is near. A network has no near. *The film has all its actors on one stage. They do not yet need each other.*
2. **It goes one way only.** The directions follow the links. The links do not feel the directions. A world that grows its own space *by* writing its own records would need that, and this one does not have it.
3. **The music is put in.** Without it there is no space. *That is now the largest thing we put in,* and this test makes it plainer than before.
4. **It is not a quantum world.** The places have directions in the ordinary sense, and restlessness is put in by hand.
5. **It is not quite a real space.** Two thirds and four fifths of the way, and it stays about there as it grows. Its distances are 7 to 8 percent too short.

*And in the small exact world the two rules pull against each other.* [Put into the reviewer's six contacts](one_film_small.py) ([numbers](one_film_small.json)), the rule lets the phase message pass when it is weak or of middle strength. But the double star, which writes best, is a shape in which the places do *not* hear the same. **What writes is uneven, and what makes space is even.**

## 7. Where that leaves the map

The hole in the middle is no longer empty. *There is a world in which things happen and there is a space.* The contradiction about contacts is milder as well: here the links are real, they move, and the tones are what the law listens to. Neither is only a drawing of the other.

**What a second film would need** is that the parts need each other:

> *Let the links feel what the places hold.* Then ask whether a world that has something to remember becomes a different space from one that has nothing.

If it does, memory shapes space, and that would be ours. If it does not, space is a stage and nothing more. *That can be tested in this same world, and it takes minutes.* **[Done the same day](WHAT_A_PLACE_HOLDS.md#5-the-scores):** an ordinary memory does not shape the space. But places keep what they hold of each other only in a space, and the music can be one sentence in place of a list.

And above it stands the question that has been there since the first page on tones: **where does the music come from?**

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
