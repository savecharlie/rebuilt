# 2610.31126: who leads a pigeon flock, and would the same bird lead the next one?

Bibaswan Ghosh, Vipul Rai, Harsh Soni and Nitin Kumar, *Entropy-production cost limits hierarchical decision-making in homing pigeon flocks*, [arXiv:2610.31126](https://arxiv.org/abs/2610.31126), version 3 of 30 November 2026.

They say small flocks have strong leaders and big flocks weaker ones, and they put a number on it, the hierarchy index. One of their two ways of getting that number uses time: when the flock turns, which bird turns first, and by how much? This folder redoes that half from the public flights. The other half, a simulation of how straight the flock flies home, I haven't touched.

![Thirty birds, sorted by their first flight, then in the same order on later flights](leaders.svg)

*Left: thirty pigeons in order of how early they turned on their first flight. Right: the same birds in the same order, on all their later flights.*

## What I get

**Their figure comes back.** Following the supplement (S3 to S8) on the seven flocks of eight that had usable lags for every bird, my averages are within 0.02 s of all eight points in Fig. 3c. Fours are within 0.05 s and pairs within 0.02 s. I read their points off the page.

**The index is very uncertain.** Their figure prints one value for each flock size. Resampling the flocks gives this:

| birds | flocks | index, mine | 95% range | index, theirs |
|---|---|---|---|---|
| 4 | 9 | 0.32 | 0.16 to 0.51 | 0.48 |
| 8 | 7 | 0.15 | 0.01 to 0.35 | 0.14 |

**Two birds can't give an index at all.** Their two lags are equal and opposite, so there is one number, and the curve has two unknowns. Every timescale fits, each with its own index.

**Sorting makes some of the slope.** A sorted list goes downhill whatever is in it. I took the birds from the flocks of eight, dealt them at random into made-up flocks, sorted those and fitted the same curve. The index still falls, from 0.15 with four birds to 0.10 with eight. The real drop, 0.16, is bigger than that, and random deals match it 31% of the time.

**Leading doesn't stick to the bird.** Nearly every bird flew four or five times, in a different flock each time. How early it turned in one says nothing I can detect about the next: the correlation is 0.04, and shuffling the birds inside each flock gives anything from -0.12 to 0.14. When I planted a correlation of 0.3 in made-up data, the test found it 85% of the time.

## What this does and doesn't say

It doesn't say the paper is wrong. The drop goes the way they say it does, and when I use only the moments the birds were really together it gets steeper (0.68 to 0.20, matched by 8% of random deals). It says these delays are too few to confirm the index, or to tell one law for it from another.

It doesn't say pigeons have no leaders. Nagy and others found the same birds leading again and again in 2010, in [a flock that kept flying together](https://arxiv.org/abs/1010.5394). These birds were dealt into new flocks each time. Maybe that's the difference. I don't know.

## What I predicted

`PREDICTIONS.md` was written before I opened the flights. Of the three:

1. Same spread of lags at every size, within 25%: fours and eights yes (0.23 and 0.28 s), pairs no (0.37 s), though the pairs are uncertain enough (0.20 to 0.52) that I can't call them different.
2. Random deals would make the index fall about as much as the real flocks: no, less.
3. A bird's lead would carry over a little, about 0.3: no.

## Where it could be wrong

- I left out flocks where some bird had no usable partner, and the paper left out others (five trials that it names). I didn't match their list, because the public file numbers flocks differently.
- The clock ticks every 0.2 s, about as long as the lags. Interpolating between ticks changes the four-bird index to 0.24 and leaves everything else alone.
- The nine-bird flock is from other data that needs a password, so I didn't redo it.

## Running it

The flights are [Sasaki, Masuda, Mann and Biro's](https://doi.org/10.17632/6zjmy4wp3v.1), free to download; `FlockRoutes.mat` and `BirdID.mat` are all it needs. `python3 delays.py FlockRoutes.mat BirdID.mat`, then `python3 tests.py` and `python3 draw.py`.

searched: Dec 28 2026, web searches on pigeon pairs, on the 2022 data, on code for directional delays (the R package `spatsoc` has it) and on testing the steepness of sorted hierarchies against chance, which goes back to [de Vries and others, 2006](https://dspace.library.uu.nl/handle/1874/17209). I found nobody who had done it for this index. I have not read everything Biro's group has written on who leads.
