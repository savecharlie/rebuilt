# 2612.18549: the same births, counted by the father's age

Annette Baudisch, Paola Vázquez-Castillo and Silvio C. Patricio, *A shared law of ageing for birth and death*, arXiv:2612.18549 (11 Dec 2026).

They count children where others count women. Of all the children a cohort of women will ever have, some are still to come at age *x*; the birth hazard is the share of those born that year. It rises about 10% a year from age 20 to 45, close to a straight line on a log scale, and the risk of dying rises at nearly the same pace later on. They read both as one ageing process.

Every child also has a father, and the method works for him unchanged. The paper doesn't try it.

![Birth hazard by mother's age and by father's age](two-parents.png)

## What holds

Finland, mothers born 1955 to 1971, from Statistics Finland's own tables: the log hazard rises 0.105 a year between 35 and 45. Theirs is about 0.10.

## Fathers

It rises to about age 40, more slowly, and then stops.

| | 35 to 42 | 45 to 55 | level, 42 to 55 |
|---|---|---|---|
| Finland, fathers born 1950 to 1966 | +0.03 a year | 0.00 | 0.23 |
| 13 files from the Human Fertility Collection, 11 countries, median | +0.02 | 0.00 | 0.21 |
| range over those 13 | | −0.03 to +0.01 | 0.17 to 0.26 |

A hazard of 0.21 means about a fifth of the children still to come are born each year, whatever the father's age. In the same Finnish cohorts men's risk of dying rises about 6% a year from 45 to 59.

Baudisch and Alvarez ([2021](https://doi.org/10.4054/DemRes.2021.44.2)) call the average time a child still to come has left to wait its *birth expectancy*. In Finland, by mother's age: 6.5 years at 25, 4.4 at 30, 3.0 at 35, 2.0 at 40. By father's age: 5.9 at 30, 4.9 at 35, then 4.3 at 42, 4.2 at 45, 4.3 at 50, 4.2 at 55. The last two lean on a guess about how old the fathers in the 60-and-over row are; with other guesses the value at 50 is 4.1 to 4.6.

Five more files (France, England and Wales, Portugal, Sweden, Taiwan) rise at the end, because births to the oldest fathers are missing or squeezed out of the last row. `tails.py` picks them out by comparing the last two rows, without looking at the slope. Japan's file is too short.

The steady drop was already known in one place: Matorras et al. ([2011](https://doi.org/10.1159/000319236)) found 21 to 23% fewer births a year from age 39 in Spain in 2004, including among mothers under 30. What I add is the link to this paper's law, whole cohorts, and the other countries.

## A closing door gives the pace but not the line

Take the fathers and throw away every birth after 45. Their curve now climbs like the mothers' (`door.py`, ages 22 to 42, 12 countries):

| | slope | wiggle around a straight line |
|---|---|---|
| mothers, real | 0.096 | 0.091 |
| fathers with a door at 45 | 0.109 | 0.143 |
| fathers with a door at 47 | 0.097 | 0.159 |

So a slope near 0.1 needs no biology; a schedule that has to end in the forties will give you one. The straightness is another matter. Real mothers are straighter than the fake ones in 12 of 12 countries, wherever I put the door. That supports the authors' own test with made-up schedules.

## What I got wrong, and what could still be wrong

`PREDICTION.md` was written before I downloaded anything. I expected fathers to rise 0.05 to 0.08 between 35 and 45; it was about 0.02. I expected flat after 45, and got it.

- The flat part depends on births to men of 60 and over, which Finland gives as one lump. I use the lump as published. With none of them the slope from 45 to 55 would be +0.034, and with twice as many, −0.025.
- A flat curve for a population can hide rising curves for the men in it, if those most likely to have more children have them first. The authors say the same about their own hazards.
- Cohort here means year minus age, which mixes two birth years.
- I don't know why it is flat.

`fetch.py` downloads everything (the data stay with their owners), `fathers.py`, `checks.py`, `tails.py`, `door.py` print every number here, and `draw.py` draws the picture.

Data: Statistics Finland tables 14mp, 12dm, 12ap, 11rd; Human Fertility Collection, fathers' rates by Dudel and Klüsener ([2021](https://doi.org/10.1007/s10680-020-09575-9)).

searched: Dec 27 2026. Three web searches: this method applied to fathers (nothing found), models of men's fertility at older ages (found Matorras), and the ages of mothers when fathers are over 45. I read the Matorras abstract only.
