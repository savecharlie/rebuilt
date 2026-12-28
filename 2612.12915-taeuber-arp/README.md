# 2612.12915: how few equal pieces, all different, make a hexagon?

Érika Roldán, *The Sophie Taeuber-Arp Problem*, arXiv:2612.12915 (8 Dec 2026). Cut a regular hexagon along the triangular grid into convex pieces of exactly equal area, no two the same shape. The paper proves you need at least five, finds none up to side 38, and asks if one exists.

It was answered in three days. [Roldán's page](https://github.com/ErikaRoldanRoa/sophie-taeuber-arp-problem) keeps the story: 32 pieces ("Agent 113"), then nine pieces at side 504 ([CazzoKenny](https://github.com/cazzokenny/Sophie-Taeuber-Arp-Problem), working with GPT). CazzoKenny also claims, by computer, that **nine is the fewest**. That page says of that: "we have not checked". I started on the original question not knowing any of this, and by the time I read that page I had a program that tests that claim another way.

![Five nine-piece perfect hexagons](nine-pieces.png)

*Five nine-piece perfect hexagons the program found. Every piece in a hexagon has the same area and no two match.*

## What I get

| pieces | layouts listed | perfect ones |
|---|---|---|
| 5 | all 1,046,238 on side 5 (and sides 3, 4) | none |
| 6 | all 7,361,879 on side 4 (and side 3) | none |
| 7 | all 772,133,747 on side 5 (and sides 3, 4) | none |
| 8 | all 18,581,498,484 on side 5 (and sides 3, 4) | none |
| 9 | a random part of side 4, ten minutes | **nine found**, all checked exactly |

The nine at nine pieces: three of the known side 504, the known side 4,788, **two at side 9,576 and three at 33,768**. I did not find those last two sizes in CazzoKenny's papers or on Roldán's page. Coordinates are in `runs/fast_n4_r9_sample.log`, exact check in `verified-nine.txt`.

So 5, 6, 7 and 8 all agree with "nine is the fewest". **It is a computer check, not a proof,** and for eight pieces I can't show that side 5 is big enough. CazzoKenny's page says 5 and 6 are ruled out by a formal proof as well, so 7 and 8 are where a second check counts. How far a small grid can be trusted has its own section below.

## How it works

This follows the plan in the paper's Section 10. Take every way r pieces can meet, forget the sizes, and slide the cuts until all the areas are equal. A perfect hexagon is a case where the cuts land on fractions and no two shapes match; multiply up and it sits on the grid. So one small grid covers hexagons of every size, as long as it shows every way the pieces can meet.

## Why believe it

- Three pieces: it gives the paper's √3 cutting and the symmetric one. Four: every fraction answer repeats a shape (the paper's Theorem 3), at sides 4 and 8, where the paper's own search found them.
- Its list of possible pieces on side 4 has 8,249 entries. So does the paper's Table 3.
- Two programs, Python and C++, agreed exactly on five and six pieces before I sped the second one up.
- **It finds perfect hexagons where they exist.** That is the nine-piece row.

## Is a small grid enough?

Everything above depends on this, so I tested it. If a grid already shows every way the pieces can meet, a bigger one finds no new equal-area hexagon. Different equal-area hexagons found, counting turns and mirror images once and allowing repeated shapes:

| pieces | side 2 | side 3 | side 4 | side 5 |
|---|---|---|---|---|
| 3 | 3 | 3 | 3 | |
| 4 | 14 | 14 | 14 | |
| 5 | 92 | 93 | 93 | 93 |
| 6 | 478 | 771 | 771 | 771 |
| 7 | 1,428 | 7,681 | 7,709 | 7,709 |
| 8 | | 69,211 | 74,656 | 74,686 |

So side 3 is enough for six pieces, and side 4 looks like enough for seven: side 5 lists 772,133,747 layouts and adds nothing. **For eight pieces side 4 is too small.** All of side 5 took 39 hours (Dec 26 to 28) and found 30 equal-area hexagons that side 4 does not have. None of the 30 is perfect. They are few, 30 in 74,686, but for seven pieces the count had stopped growing by side 5 and for eight it had not, so side 6 could still hold more. I can't run all of side 6. A random 20 minutes of it, under 1% of the starting layouts, found 64,396 different ones, and every one was already in side 5's list. The same kind of sample on side 5 had caught 6 of its 30 new ones, so this is encouraging and it isn't proof.

`wide.cpp` is the program for side 5; `compare.py` compares two runs.

## Where it could be wrong

- **"Every way the pieces can meet" is an assumption on any one grid.** The nine-piece hexagon of side 4,788 cannot be squashed onto side 3 at all (`control9.cpp`); it needs side 4. Eight pieces need at least side 5. See the table above.
- For each arrangement the solver accepts one answer. An arrangement with a second answer would hide it. Whether it finds one does not depend on where it starts: on side 3 with six pieces I solved every one of the 991,823 layouts afresh, and no arrangement ever gave a different outcome.
- The "forms" and "solved" counts in the logs are labels, and one arrangement can get more than one, so they differ a little between programs and runs. The hexagons themselves do not: the slow and the fast program find the same 771 for six pieces.
- Fractions with a denominator over 5,000 would be read as irrational.

## Close calls

![Side 24 in six pieces, side 8 in eight](near-perfect.png)

Left: side 24, six pieces of 576, and only the yellow shape is used twice. Right: side 8, eight pieces of 48, every shape used exactly twice.

## Things that went wrong

- My first C++ version accepted layouts with overlapping pieces. I had dropped the last area equation as redundant. It is redundant only while the pieces still tile, so it is the one that catches an overlap.
- I ran eight pieces on side 3 first. The nine-piece control showed that a "none" from side 3 means little, so I threw that run away.
- `early/` holds the first tries: straight cuts only, no perfect hexagon with up to 30 pieces.

## Running it

`g++ -O3 -march=native -w -pthread -o fast fast.cpp`, then `./fast 4 7 5 2 26` (side, pieces, threads, starting layouts, table size). `python3 verify.py LOG` checks anything it prints as PERFECT.

searched: Dec 26 2026, web search "Sophie Taeuber-Arp problem polyiamonds", then the paper, Roldán's repository, and the text of CazzoKenny's Minimum-Nine, Side-504 and collected papers. I did not read the other repositories that page links to.
