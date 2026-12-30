# Two on one food

**Paper.** Junping Shi and Yixiang Wu, *A Counterexample to Competitive Exclusion in a Chemostat with Unequal Removal Rates*, [arXiv:2612.45542](https://arxiv.org/abs/2612.45542), 28 December 2026.
**To play with:** [keep them both alive](https://savecharlie.github.io/suspect-the-ruler/enough-for-two/tank.html). **Essay:** [Enough for two](https://savecharlie.github.io/suspect-the-ruler/enough-for-two/).

Two species live on one food in a stirred tank. Each eats faster when there's more, and each is lost at its own rate. The conjecture said the one that can get by on less always ends up alone. Shi and Wu found a loop on which both live for ever. Their computed loops are saddles, so the smallest nudge ends it, and Remark 9.5 asks whether a loop that attracts is possible in the same class of models. As far as I can compute, it is.

## Their loop, rebuilt
`orbit.py theirs`, written from the paper. kappa, mu, the period and lambda-2 at three values of epsilon agree with Table 2 and all six multipliers with Table 3, to within one in the last digit printed. The one exception is the range of S, which I read off the solver's own steps.

## One that attracts
`tank.py`: D = 0.01, S_in = 101, d1 = 110, d2 = 220, with

    f1(S) = 109 + S
    f2(S) = 216.8 + 0.6 (S-1) + 1.65 L((S-1)/0.03) + 3 L((S-0.855)/0.03),     L(x) = 1/(1+e^-x)

for S above 0.4, bent down to f(0) = 0 below that the way the paper's (7.3) does it. Both rise everywhere (slopes at least 1 and 0.6), and both are C1. They break even at S = 1 and S = 0.9574, so the conjecture says species 2 ends up alone.

There's a closed loop of period 5.7334 with S between 0.805 and 1.187 and both species present. Its multipliers are 0.870 ± 0.365i, of size 0.943, so what's left of a small nudge shrinks by about 6% each time round. From 30 starting points, two solvers that work in different ways (an explicit Runge-Kutta and an implicit BDF) agree every time: 9 settle onto the loop and 21 end with species 2 alone. That state attracts too. It always does.

Species 1 is a plain eater. Species 2 does well in still water. In a big swing it loses more in the famine than it gains in the feast, and it's species 2's own eating that keeps the swing going.

## Why it can happen
1. On any closed loop with both species present, the average of f_i - d_i is zero, so the product of the two multipliers is exp of the integral of -D - f1' x1 - f2' x2, which is less than 1. It's always less than 1.
2. So if the two multipliers are a complex pair, both are inside the unit circle and the loop attracts.
3. In Shi and Wu's limit of small epsilon, write E for the size of the swing. One turn changes E by epsilon times (what species 2 puts in, minus the losses), and changes log z by G(E), the integral of g once round the loop. To leading order the return map is [[1 + O(eps), -eps J], [G'(E), 1 + O(eps)]], with J < 0 as in their Lemma 4.2, and the multipliers are 1 ± sqrt(-eps J G'). G' has the sign of the slope of the average of g, because the average itself is zero there. If the average of g **falls** as the swing grows, the off-diagonal product is negative and of order epsilon, the pair is complex, and step 1 finishes it. If it rises, as with their u + u², it's a saddle.
4. Their g can be bent to do that: g = eta (u + u² - c u⁴ - mu). For small swings a, the average falls once c a² > 2/3, and species 2 still feeds the swing while c a² < 1. Between the two there should be an attracting loop for every small enough epsilon, still with lambda-1 < lambda-2 and d1 = 2 d2.

`orbit.py bent` tries that at a = eta = 0.1. At epsilon = 0.002 the multipliers are real and one is above 1 at c a² = 0, 0.3 and 0.6; at 0.7, 0.8 and 0.9 they're a complex pair with product below 1. It also finds the two ends of the window numerically; they're at the end of `out_bent.txt`.

`limit.py` checks step 3 as epsilon goes from 0.002 down to 0.000005, at c a² = 0 and 0.8. The two entries go to -eps J and G' (within 1% at the smallest), and the gap between the multipliers agrees with the square root to 4 and 7% at 0.002 and 0.2% or better from 0.00002 down. At 0.002 the first entry by itself is nowhere near its limit, and at c a² = 0 it has the other sign; only the multipliers are close that early. (Added later on 30 December 2026.)

## Not checked
This isn't a proof. Steps 1 and 2 are short and I believe them; 3 and 4 are an outline of how the paper's own argument would go. The loop in `tank.py` is computed, not enclosed by interval arithmetic. Rows in `out_bent.txt` with a negative kappa/k0 mean a negative inflow, and aren't chemostats. The two-step f2 was found by search and I don't know a creature that has it. I searched the web twice on 30 December 2026 for an attracting loop with constant yields, rising growth and unequal removal, and found none; that isn't a thorough search.

Not sent to the authors yet.

## Running it
`python3 orbit.py theirs`, `orbit.py bent`, `limit.py`, `tank.py check`, `tank.py loop`, `tank.py starts`. Each takes about a minute or less. The `out_*.txt` files are what they printed.
