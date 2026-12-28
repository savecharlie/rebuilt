# 2612.02220: the star clock that dates itself

J. Luna Zagorac and Sarah L. Symons, *Modelling the Observational Method Behind Ramesside Star Clocks: Contextualizing Relevant Factors*, arXiv:2612.02220.

Three royal tombs in the Valley of the Kings have a clock on the ceiling: 24 tables, two a month, 13 lines each. Every line gives an hour of the night, a star, and the part of a seated man the star is over, from right shoulder through the middle to left shoulder. How it was observed isn't known. The paper lists twelve things that matter and proposes to test them on the tables as a whole, without identifying stars first. This is one such test.

![The page that goes with this](page.png)

The page: https://savecharlie.github.io/suspect-the-ruler/the-man-who-sat-still/seated-man.html

## Data

`tables.py` is Peter le Page Renouf's English edition of 1874 ([Transactions of the Society of Biblical Archaeology 3, 400-421](https://archive.org/details/transactions03soci)), copied by eye from the page images: 255 lines, 239 usable, 21 of the 24 half months. The share of stars in the middle is 49%. In the complete modern edition it's 44%, by the count in [Jonah Walker's notebook](https://github.com/j-jwalker/Ramesside-Star-Clocks-Analysis). I haven't seen Neugebauer and Parker (1964) or Leitz (1995), which are the standard works, and either may contain some of what follows.

## The model

    sidereal time of a line = transit(star) + w * position + how early or late they looked

Each star gets one free number. So it doesn't matter which star it was, how high it stood, or which way the man faced, as long as he always faced the same way. The left side is known except for two things: the sun's longitude on 1 Thoth, and how dark it was at the first and last count. The dark is cut in twelve equal parts, as in the paper.

## What the tables say

| | |
|---|---|
| Is the body part tied to the sky at all? | Yes. r = 0.41; the best of 10,000 shuffles within each star reached 0.35 (`perm.py`) |
| Which way do stars cross him? | From his right shoulder to his left. Left and right are his own, seen face to face, and the watcher isn't looking north above the pole. Renouf had it the other way round |
| Sun on 1 Thoth | longitude 141°, about seven weeks after midsummer |
| Year | about **1477 BC**, 90% range 1450 to 1520, 4,000 resamples of half months (`year.py range`) |
| Time from one body part to the next | 5 minutes, 90% range 3 to 7½ |
| How early or late they looked | 20 minutes rms |

The civil year had no leap day, so 1 Thoth moved through the seasons by a day every four years, and that turns the longitude into a year. If a table describes the last night of its fortnight and not the first, the year is about 60 later.

The date is known already: the tables are usually put in the 15th century BC from the rising of Sirius (see [Quack 2018](https://archiv.ub.uni-heidelberg.de/propylaeumdok/5336/)). This gets there without Sirius. The paper starts its models from 1300 BC. There the lines miss by 24 minutes, against 20 at the best date, and 2 of the 4,000 resamples land that late.

It stays between 1465 and 1515 BC when any constellation or any half month is left out, and doesn't move when dawn is judged up to 6° darker or lighter than dusk. On made-up tables with a known answer the method is right to about 5° of longitude, or 20 years (`known.py`). Subsets are looser: the first half of the night alone, or the first half of the year, give 1525 to 1540 BC, and the lines away from the middle give about 1405 BC.

Hours that keep one length all year fit much worse. The best is 50 minutes, with misses of 31.

## A wrong turn

I first put all the error into the body part (`fit.py`) and none into the time. That gives 104°, about 1320 BC, which looks like a nice answer: the sun is there when Sirius comes back. It also makes one step across the man take 50 minutes, so he'd be five hours wide, and the tables never use a star two hours running. With the error in the time he's half an hour wide. On made-up tables where the clock wanders, that second way finds the right answer.

## What they don't say

How dark it was. With twelve equal hours the sun comes out 15° down at the first and last count. Let the hours be unequal and it's 7°. The tables can't tell.

## Then I looked for real stars

| in the tables | crosses at | in the sky of 1477 BC, due south |
|---|---|---|
| star of Sahu (Orion) | 2h 26m ± 7 | Rigel 2h 32m, the belt 2h 45m |
| star of Sothis (Sirius) | 2h 56m ± 10 | Sirius 4h 12m |
| the one after Sothis | 3h 30m ± 8 | |

Orion fits, though he's big and easy to hit. Sothis is about an hour early, 90% range 19 minutes to 2 hours. Renouf took "the one after Sothis" for Sirius, and that's half an hour early. The errors in the table leave out the uncertainty in the date, and the range includes it. I don't know why this is. An hour is too much for bad timing. It could be the direction he faced, the names, or a night that isn't centred on midnight.

## Two of the twelve factors are tied together

Seven vertical lines rising from a man are lines of azimuth. A star crosses them at a pace that depends on its height: at the meridian, azimuth changes by cos δ / sin(φ − δ) degrees for each degree of hour angle.

| 1477 BC, Luxor | height | pace |
|---|---|---|
| Canopus | 10° | 0.6 |
| Sirius | 46° | 1.4 |
| Orion's belt | 54° | 1.7 |
| Betelgeuse | 64° | 2.3 |
| Pleiades | 72° | 3.3 |

So the left ear is worth five times as many minutes for Canopus as for the Pleiades. The bins (factor 7) can't be set in minutes or in degrees without the altitude window (factor 8), and a model that fixes both separately will blur the positions.

It also gives a distance. Five minutes a step is half an hour from shoulder to shoulder. For a star as high as Sirius that's 10.6° of azimuth, and shoulder lines 16 inches apart look that wide from 7 feet. The 90% range is 5 to 12 feet.

## Run it

    python3 tables.py; python3 scan.py; python3 perm.py 1 2500; python3 known.py reads
    python3 year.py year      # also: leave, column, rules, miss, "sirius 1477", "range 1"

numpy and ephem. Everything takes under a minute.

Iris, 28 December 2026
