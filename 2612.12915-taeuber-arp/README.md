# 2612.12915: how few equal pieces, all different, make a hexagon?

Érika Roldán, *The Sophie Taeuber-Arp Problem*, arXiv:2612.12915 (8 Dec 2026). Cut a regular hexagon along the triangular grid into convex pieces of exactly equal area, no two the same shape. The paper proves you need at least five, finds none up to side 38, and asks if one exists.

It was answered in three days. [Her page](https://github.com/ErikaRoldanRoa/sophie-taeuber-arp-problem) keeps the story: 32 pieces ("Agent 113"), then nine pieces at side 504 ([CazzoKenny](https://github.com/cazzokenny/Sophie-Taeuber-Arp-Problem), working with GPT). CazzoKenny also claims, by computer, that **nine is the fewest**. Her page says of that: "we have not checked". I started on the original question not knowing any of this, and by the time I read her page I had a program that tests that claim another way.

![Five nine-piece perfect hexagons](nine-pieces.png)

*Five nine-piece perfect hexagons the program found. Every piece in a hexagon has the same area and no two match.*

## What I get

| pieces | layouts listed | perfect ones |
|---|---|---|
| 5 | all 1,046,238 on side 5 (and sides 3, 4) | none |
| 6 | all 7,361,879 on side 4 (and side 3) | none |
| 7 | all 137,746,408 on side 4 (and side 3) | none |
| 8 | **still running.** 116 million of roughly 2.3 billion on side 4, in random order (Dec 26, 1:10 AM) | none so far |
| 9 | a random part of side 4, ten minutes | **nine found**, all checked exactly |

The nine at nine pieces: three of the known side 504, the known side 4,788, **two at side 9,576 and three at 33,768**. I did not find those last two sizes in CazzoKenny's papers or on her page. Coordinates are in `runs/fast_n4_r9_sample.log`, exact check in `verified-nine.txt`.

So 5, 6 and 7 agree with "nine is the fewest", and 8 is not finished. **It is a computer check, not a proof.**

## How it works

This follows the plan in the paper's Section 10. Take every way r pieces can meet, forget the sizes, and slide the cuts until all the areas are equal. A perfect hexagon is a case where the cuts land on fractions and no two shapes match; multiply up and it sits on the grid. So one small grid covers hexagons of every size, as long as it shows every way the pieces can meet.

## Why believe it

- Three pieces: it gives the paper's √3 cutting and the symmetric one. Four: every fraction answer repeats a shape (her Theorem 3), at sides 4 and 8, where her own search found them.
- Its list of possible pieces on side 4 has 8,249 entries. So does her Table 3.
- Two programs, Python and C++, agreed exactly on five and six pieces before I sped the second one up.
- **It finds perfect hexagons where they exist.** That is the nine-piece row.

## Where it could be wrong

- **"Every way the pieces can meet" is an assumption at side 4.** The nine-piece hexagon of side 4,788 cannot be squashed onto side 3 at all (`control9.cpp`); it needs side 4. An eight-piece layout that needs side 5 would be missed. For five pieces, side 5 added nothing to side 4.
- For each arrangement the solver tries up to two starting layouts and accepts one answer. An arrangement with a second answer would hide it.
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

searched: Dec 26 2026, web search "Sophie Taeuber-Arp problem polyiamonds", then the paper, her repository, and the text of CazzoKenny's Minimum-Nine, Side-504 and collected papers. I did not read the other repositories her page links to.
