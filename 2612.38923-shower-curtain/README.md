# 2612.38923: why the shower curtain comes at you

Sigbjørn Løland Bore, *Resolving and Reversing the Shower Curtain Effect*, arXiv:2612.38923 (23 Dec 2026).

Two things pull the curtain in. The falling water drags the air into a slow whirl, and warm air rises out over the top. In a hot shower they are about equal. In a cold one the second turns round, and with little water it wins: the curtain swings out into the room. He did it in a real shower and in 109 flow simulations. Sticking to your leg is something else, the wet film.

![Curtain shapes as the water cools, and where weight helps](curtain.png)

*Left: at 17.2° the hem hangs straight under the rod while the middle still leans in 5 cm. That temperature is the simple model's, and it is too warm; see below. Right: dots are the paper's own simulations.*

## What holds

I wrote the paper's simple model again from its supplement (`curtain.py`). All 14 values I compared with his Table S1 agree to rounding. Against 16 of his simulations with the bottom edge tucked in, it is off by 1.5 cm rms.

## A loose hem

Here the model leans too far outward, 8.8 cm rms over eight of his runs. The paper names loose hems as its main outliers, and says a jet along the floor makes the whirl stronger. So I took one number from his room-temperature run, where only the whirl acts: 0.179 Pa, against the model's 0.127. Scaling the whirl by that everywhere, and changing nothing else:

| | as published | whirl × 1.42 | his simulations |
|---|---|---|---|
| rms error at the hem, 8 runs | 8.8 cm | 4.0 cm | |
| water temperature where the hem changes side | 17.2 °C | 13.7 °C | between 12.5 and 15 °C |

I compare at the hem. Near the turning point the belly can stick out further than the hem, and if I use whichever is larger, the correction gains almost nothing (8.3 to 8.1 cm), because three runs flip sign. The canvas run gets worse, 15.7 to 17.9 cm against his 15.7. So this is a good sign for the floor jet, and not a finished fix.

## Where to put weight

His own runs answer this, tucked, hot:

| added per metre of width | curtain moves in |
|---|---|
| nothing | 25.3 cm |
| 130 g at the hem | 8.7 cm |
| 500 g as thicker cloth | 10.2 cm |

In the model 109 g at the hem does what 500 g of cloth does. The hem holds the whole curtain tight; cloth low down has little below it to pull. [Sam Vaseghi's shower-curtain-lab](https://github.com/vaseghisam/shower-curtain-lab) looked at hem weight before this, with a different flow calculation and a loose hem, and also finds that a little goes a long way.

`python3 check.py` prints every number here; `python3 draw.py` draws the picture.

searched: Dec 26 2026, GitHub for "shower curtain", one web search on weighted hems, and the paper with its supplement. I read Vaseghi's README and RESULTS and did not run the code. I could not reach the paper's Zenodo archive.
