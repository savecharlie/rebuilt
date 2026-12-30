# Which way the bread turns

**Paper.** E. C. P. Breard, *Stochastic flight dynamics of slender and disc-shaped projectiles: A baguette versus naan throw-off*, [arXiv:2612.42734](https://arxiv.org/abs/2612.42734), 26 December 2026.
**Game:** [throw a naan both ways and say what it is](https://savecharlie.github.io/suspect-the-ruler/which-way-the-bread-turns/bread.html). **Essay:** [Which way the bread turns](https://savecharlie.github.io/suspect-the-ruler/which-way-the-bread-turns/).

The paper ends: "The pitching moment of a naan is the main unknown." It borrows a Frisbee's. It says its ten outdoor throws can't choose between candidate moments, because speed and spin weren't recorded and distance depends on both, and it asks for sideways displacement to be recorded next time. This is about what the sideways part would tell you.

## The rebuild
`bread.py` is the paper's full six-degree-of-freedom model, written from Appendix B with a different state (the symmetry axis and the whole angular momentum in the fixed frame, no quaternion). I wrote it before opening the author's code.

| | paper | here |
|---|---|---|
| one flat throw, no scatter | 36.2398 m, 5.5 m aside | 36.2379 m, 5.54 m |
| 14 degrees: naan, baguette, naan wins | 33.99 m, 23.05 m, 95.2% | 33.88 m, 22.96 m, 95.2% |
| 38 degrees | 29.20 m, 26.60 m, 57.1% | 29.13 m, 26.57 m, 56.3% |
| three other moments, both angles (Table VI) | | within 0.4 m and 1.5 points |

## What the side says
Throws like the outdoor ones: a 20 cm, 120 g naan, about 10 degrees up. Speed (16 to 34 m/s), spin (3 to 14 rev/s) and nose angle (2 to 16 degrees) drawn blind. Only throws of 40 m or more kept. "Turn side" is left for anticlockwise spin seen from above, right for clockwise.

| moment | lands on the turn side | median |
|---|---|---|
| three Frisbee fits | 91 to 94% | 8 to 10 m that way |
| the paper's small positive one | 4% | 18 m the other way |
| flat disc, no constant term | 12% | 14 m the other way |

- **What it measures** is the angle at which the moment is zero, hardly at all its strength. The side changes at about 3 degrees nose up, for slopes from 0.06 to 0.43 per radian.
- **A thrower's habitual tilt spoils it.** With a steady 15 degree tilt a flat disc lands on the turn side 46% of the time. The tilt stays put when the spin is reversed and the bread's own turn doesn't, so throw half each way. Five each way gave the right answer in at least 99% of resamples, for tilts of -15, 0 and +15 degrees.
- **A crosswind doesn't spoil it** (added 30 December 2026). A steady 2 m/s from the side moves the median landing by 2 to 4 m; at worst a Frisbee moment still comes down on the turn side 84% of the time and a flat disc 16%. At 4 m/s single throws get muddier, 72% and 28%, and five throws with each spin still told the two kinds apart in every one of 3,000 draws. `out_wind.txt`.
- **It needs a hard throw.** At 12 m/s every moment drifts a little to the same side.
- **It doesn't settle the steep throw.** At 38 degrees, breads that balance at 2 degrees or less beat the baguette 3 to 34% of the time. Those at 6 degrees or more, 9 to 75%.

Disc golfers call the two sides turn and fade, and know them well. I searched twice on 29 December 2026, for disc pitching moments and for naans, and found nothing that uses the side to tell what a bread's moment is. That isn't a thorough search.

## Not checked
I haven't thrown any bread to test this. It rests on the paper's force laws, which come from Frisbees and plates. The wind I tried is steady, with no gusts. Real naans aren't round, and a lopsided one may do something else.

## Running it
`python3 check.py one` (or `38`, `14`, `moments38`, `moments14`), `sides.py`, `unknown.py`, `steep.py`: each says how at the top, and each takes about a minute or less. The game's own copy of the physics gives the same single throw, 36.2379 m. The `out_*.txt` files are what they printed.
