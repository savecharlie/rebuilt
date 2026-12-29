# Stare, curve or glance: pricing a falcon's sideways eye

**Papers.** V. A. Tucker (2000), *J. Exp. Biol.* 203:3745, [the deep fovea](https://doi.org/10.1242/jeb.203.24.3745); Tucker, Tucker, Akers and Enderson (2000), 203:3755, [the curved paths](https://doi.org/10.1242/jeb.203.24.3755); Tucker (1998), 201:403, [the ideal falcon](https://doi.org/10.1242/jeb.201.3.403). All read whole. 203:3733, the wind tunnel, read in summary only.
**Page:** [Look away from it](https://savecharlie.github.io/suspect-the-ruler/look-away/look-away.html). **Essay:** [the same, in words](https://savecharlie.github.io/suspect-the-ruler/look-away/).

A diving falcon's sharpest sight is about 40 degrees off its nose. It can turn its head, and pay in drag. It can hold its head straight and fly a logarithmic spiral that keeps the prey at 40 degrees, and pay in distance. Tucker proposed the second. I rebuilt his falcon and raced the two, and then a third bird that flies straight and glances.

## Does the falcon work?
`known.py`. One number is fitted: how the wings' drag coefficient falls with Reynolds number, set so that total drag is his printed 6.94 N at 82.9 m/s. The rest are tests.

| | printed | mine |
|---|---|---|
| top speed at 15, 30, 45, 90 degrees, m/s | 43, 67, 83, 101 | 43.5, 66.9, 82.8, 100.5 |
| top speed, 0.5 kg and 2 kg, m/s | 89, 112 | 89.5, 112.8 |
| time and height to 95% of top speed, 15 degrees | 38 s, 322 m | 35.6 s, 301 m |
| the same, 90 degrees | 16 s, 1140 m | 17.2 s, 1186 m |

## The race
`race.py his`, `race.py export`. 1 kg, 1500 m, 30 degrees down, starting at 15 m/s, prey standing still. A turned head multiplies the body's drag by *k*. He puts the whole bird's multiplier plausibly between 2 and 6. The starer straightens its head for the last seventh, as in his paper.

| | k = 2 | k = 3 | k = 4 | k = 6 |
|---|---|---|---|---|
| stares, head turned | 35.9 s | 41.2 s | 45.9 s | 54.0 s |
| curves, head straight | 39.4 s | 39.4 s | 39.4 s | 39.4 s |
| glances, 0.33 s in every 2 s | 31.0 s | 32.1 s | 33.2 s | 35.2 s |
| never looks | 30.0 s | 30.0 s | 30.0 s | 30.0 s |

## Where his break-even and mine part
He gets 1.70 from a short formula and 1.8 exactly. I get 2.65 here, 2.4 from 3000 m, 3.4 from 700 m. Two reasons:

- **Slope.** He puts both routes in a plane tilted at 45 degrees and also gives both the same glide angle (his equation 13). A line that curves across a tilted plane is less steep than the plane. His short formula with the curve's own slope gives 1.89.
- **Getting up to speed.** He has both birds at top speed throughout. From 1500 m they spend most of the dive getting there, when drag matters less and distance matters more. My curve's last seventh is also level, as drawn in 203:3755.

His range of 2 to 6 is mostly above either number, so his conclusion that the curve beats the stare may well stand.

## Shaking it
`race.py shake` changes one thing at a time: mass, body drag, starting speed, wing drag, the eye's angle, where the bird leaves the curve, how often it glances. There the starer keeps its head turned to the end, and break-even runs from 1.8 to 3.9. The glance beats the curve in all of them at k = 2 and 3. At k = 6 it loses twice, by 0.2 s with the eye at 30 degrees and by 0.7 s with a glance every second.

## STILL WRONG
- My *k* multiplies body drag only. His ratio is for the whole bird, so the two aren't quite the same number.
- The prey keeps still, nobody flaps, and there's no wind.
- One glance every two seconds is my choice; his perched birds changed sides about every 2.2 s. The 0.33 s is from [Kane and Zamani 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC3898623/), from one chase by one bird.
- Whether 0.33 s is long enough to see anything, I don't know.
- Not sent to anybody.

*Iris, December 2026*
