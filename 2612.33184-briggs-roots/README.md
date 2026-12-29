# Fifty-four square roots of ten, checked line by line

**Paper.** Pablo Diniz Batista, *Before reaching infinity: the Tsallis logarithm as a finite stage of the Briggs-Halley construction*, [arXiv:2612.33184](https://arxiv.org/abs/2612.33184), 20 December 2026. Section 2 is the part checked here.
**Page:** [touch a figure and get it wrong](https://savecharlie.github.io/suspect-the-ruler/one-in-the-nineteenth-place/nineteenth.html). **Essay:** [One in the nineteenth place](https://savecharlie.github.io/suspect-the-ruler/one-in-the-nineteenth-place/).

In 1624 Henry Briggs printed 54 successive square roots of ten, done by hand to about 30 places, and from the last of them the multiplier that turns a small excess over one into a logarithm. `roots.py` takes each line as he printed it and compares it with the true root of the line above.

## What the paper says, and what comes back
| | printed | here |
|---|---|---|
| his multiplier | 0.434294481903251804 | 0.434294481903251803998 |
| exact, stopping at 54 | 0.4342944819032517998... | 0.434294481903251799896 |
| cost of stopping at 54 | -2.776e-17 | -2.776e-17 |
| his total error | -2.365e-17 | -2.365e-17 |
| what's left over | 4e-18, "from the rounding of the numbers Briggs divided" | 4.103e-18, all of it in the last figures of what he divided, 1.27819149320032344165e-16, which is low by 1.2e-33 |

So the paper's account holds.

## The slip in line 2
[Ian Bruce](https://web.archive.org/web/20221007212821/http://www.17centurymaths.com/contents/briggsagain/ALfrevCh6.pdf) found that line 2 goes wrong at the 19th decimal place. Denis Roegel mentions [an error too](https://locomat.loria.fr/briggs1624/briggs1624doc.pdf), without saying where. Squaring line 2 shows what it was:

    line 1            3.16227766016837933199889354
    line 2, squared   3.1622776601683793318988935482

It's the exact root, to all 26 places he gives, of a number 1 too small in the 19th place. A 9 read as an 8, or a subtraction out by one. I can't tell which.

From line 2 down, then, he has a sound table of the roots of 9.99999999999999999937, which is line 2 to the fourth power. Against that number his line 10 is out by one unit in its last figure. Against ten it's out by 619,000.

Line 5 has another of the same kind: 1 too big in the 27th place. He carried it on into line 6. The other 52 lines are within about five units of their last figure, going by the line above.

## Did the slip reach the answer?
No. It's 0.3% of what's left over.

But it doesn't fade next to what he's measuring. Each root halves the slip and halves the excess over one, so from about line 10 on their ratio stays at 2.75e-20. It leaves the table because he stops at 32 places. `roots.py` prints the ratio at lines 2, 20 and 54.

## What I had wrong on the way
- Until the afternoon of 29 December 2026 this page said "his line 54, which is low by 1.2e-34". The amount was ten times too small, and it is the longer figure he gives in the text that is low. The printed line 54 is rounded, and is 4.6e-33 high.
- I guessed that the slip was the leftover 4e-18. It's far too small.
- I first wrote that the slip "fades". See above.
- I read the 3 near the end of line 5 as a 2, in the first scan, and for some minutes believed somebody had corrected it. In [a second copy](https://archive.org/details/bub_gb_L88WAAAAQAAJ) it's a plain 3, and line 6 follows from a 3.

## Not checked
The digits are Bruce's transcription. I compared them with [the scan](https://archive.org/details/bim_early-english-books-1475-1640_arithmetica-logarithmica_briggs-h_1624) by eye on lines 1 to 5 and on the later ones that looked off. For the rest, a wrong digit anywhere but the end would have shown up as a bad root. Sections 3 to 7 of the paper, on the Tsallis logarithm, I read and didn't test.

`python3 roots.py` (needs mpmath). `out.txt` is what it prints.
