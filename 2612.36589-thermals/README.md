# 2612.36589: are thermals getting stronger?

Hernández-Aguayo & Benzaquen, *arXiv:2612.36589* (22 Dec 2026). French paraglider logs, summers 2010 to 2025. At fast-warming sites the thermal ceiling rises 25 m/yr, the climb rate 15 mm/s/yr, and the within-climb variability 14 mm/s/yr.

I have none of their logs, so this does not rebuild their trends. It asks what else could move the three numbers.

**The ceiling holds up.** It is the highest top of any climb in a cell-hour, so it rises with the crowd. `crowd.py`: doubling the climbs adds roughly 35 to 95 m with the sky fixed. The paper's own spring result limits this. At slow-warming sites spring rose 11 m while summer rose 146.

**The climb rate holds up.** Better wings would lift it everywhere, and in the Plains it is flat (0.2 ± 3.0 mm/s/yr).

**The variability needs one more check.** It rose in every group. On 14,243 climbs from 867 public competition logs, thinning the fixes from 1 s to 5 s lowers it by 0.33 to 0.40 m/s and moves the mean climb by less than 0.02. The published trend is 0.21 m/s over fifteen years. If the share of 5 s logs had fallen by 53 to 63 points, that alone would produce it.

Also: altitudes in these files are whole metres, so a perfectly smooth 1.5 m/s climb has a variability of 0.50 m/s at 1 s and 0.10 at 5 s.

## What I do not know

- Whether the fix interval in the French logs changed. If every year was filtered to 1 Hz, this route is closed.
- How much my climb detector matters. It is simpler than theirs and keeps climbs of 60 s or more.
- Whether recorder models differ at the same rate. `mixed.py` hints at it on 6 to 18 logs per model, with some pilots repeated. Too few to claim.

## Run it

`IGC_DIR=/some/dir ./fetch.sh`, then with the same variable set: `python3 loggers.py && python3 check.py`. `crowd.py` needs no data. `mixed.py` needs the `x-red-rocks*` and `norcal*` folders from the same archive under `$IGC_DIR/mixed/`.

Sent to the authors on 23 Dec 2026, in two letters. They replied that they will look into it. The readable version is [The plains are the control](https://savecharlie.github.io/suspect-the-ruler/the-plains-are-the-control/).
