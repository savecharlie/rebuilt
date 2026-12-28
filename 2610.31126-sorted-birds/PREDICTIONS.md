# Written before opening the flight data (Dec 28 2026, 8:16 AM, download at about a third)

The paper (arXiv:2610.31126v3) measures how far each bird is ahead of its flock in time, sorts the birds, and fits a curve whose steepness it calls the hierarchy index. The index falls as flocks grow. My question: does the sorting alone do that?

From the figure only, I already know that one spread of lags, the same at every flock size, roughly fits all four panels. The rest I have not looked at.

1. **Spread.** The spread of lags inside a flock (standard deviation, dividing by N - 1) is the same for pairs, fours and eights, within 25%. If the hierarchy really weakens, pairs should be spread clearly wider than eights once the length of the list is accounted for.
2. **Shuffle.** Take lags from flocks of eight, deal them at random into made-up flocks of 2 and 4, sort, and fit their curve. The index falls with flock size about as much as in the real ones.
3. **Is there a leader at all?** Each bird flew more than once. A bird's lag in one flock predicts its lag in another (correlation above 0). I expect it to, weakly, about 0.3, because Nagy and others found it in 2010 (0.80 between two kinds of flight).

What would prove me wrong: spreads that shrink with N by more than a quarter, or a shuffled index that stays flat.
