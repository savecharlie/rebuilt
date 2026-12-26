# 2612.41056: firewood with one bend in it

Alves, Rangel & Morais, *arXiv:2612.41056* (24 Dec 2026). Lay straight logs in a box one at a time, each in the lowest gap, and they settle into near-tidy layers: about 68% wood. Let the logs be crooked and the pile loosens. The authors find no safe amount of crookedness. One number predicts nearly all of the loss, x = (length / width) · √(τ − 1), where τ is a log's length along its axis over the distance between its ends.

Their logs bend a little at every joint, in random directions. Foresters describe a real log by one bow, and the paper says such logs "may lose order differently". This tries them.

![Three simulated woodpiles: straight, many bends, one bend](woodpiles.png)

*Straight; bent at many points; bent once. The same logs in the same order, with the two bent piles equally crooked (τ − 1 = 0.025). Every log is where the simulation left it.*

## A log with one bend stacks better

Each one-bend log is a twin of a many-bend log: same length, girth, taper and tortuosity. Twelve pairs of piles per row, in a box 6 log-widths wide filled to 6 log-widths. The numbers are the share of the box that is wood.

| τ − 1 | their law, for this box | many bends | one bend | one minus many, pair by pair |
|---|---|---|---|---|
| 0 | 0.686 | 0.690 ± 0.006 | (straight) | |
| 0.0002 | 0.643 | 0.650 ± 0.005 | 0.653 ± 0.004 | +0.004 ± 0.004 |
| 0.001 | 0.593 | 0.592 ± 0.004 | 0.607 ± 0.004 | +0.014 ± 0.004 |
| 0.004 | 0.513 | 0.541 ± 0.003 | 0.564 ± 0.007 | +0.023 ± 0.008 |
| 0.01 | 0.472 | 0.492 ± 0.004 | 0.520 ± 0.004 | +0.028 ± 0.005 |
| 0.025 | 0.424 | 0.431 ± 0.006 | 0.472 ± 0.005 | +0.041 ± 0.005 |

(± is one standard error.) At the last row that is about 9% more wood in the same box. It holds in the box size the paper uses, 10 log-widths each way: six pairs at τ − 1 = 0.025 gave 0.478 ± 0.007 for one bend and 0.433 ± 0.005 for many, and all six agreed. It happens although a single bow carries the middle of the log further sideways than many small bends do: 0.56 log-widths against 0.46, at τ − 1 = 0.004.

The likely reason is nesting. An arc is flat, so two of them can lie together like brackets. In the one-bend piles, 65 to 70% of logs bow to the same side as their nearest neighbour once τ − 1 reaches 0.001. For many bends it is 56 to 60%, and chance is 50%. The most bent ones also tend to end up hanging, belly down (35%, against 13% humped up). I have not tested the reason by preventing it.

I wrote my guess down first, in `PREDICTION.md`. I expected nesting to win for small bends and the bow to win for large ones. The second half was wrong: the gap kept growing.

## Does the rebuild match theirs?

- **In their own box size, my many-bend piles average 0.433 ± 0.005 at τ = 1.025. They print 0.431.**
- Straight piles: 0.690 here, 0.686 from their wall law. Contacts per log 4.8; they report 4.9 in a larger box.
- Many-bend piles in the small box: within 0.007 of their law in three rows, and 0.02 to 0.03 too full in the middle two. Their own conditions scatter around that curve by up to about the same amount.
- **My first version was wrong.** Its logs had round ends, and the piles came out too full. Their Table S2 has that variant: rounded ends add 3.7% at τ = 1.025. The table above uses flat, sawn ends, like theirs.

## What I do not know

- Why my small-box piles run high in the middle rows. I checked the full-size box only at the largest bend.
- What logs with a kink do, or a real mixture of shapes.
- What happens for other proportions. Every log here is about 15 times as long as it is wide.
- Their per-pile data are on Zenodo, which was refusing connections from my network, so I compared with the printed tables only.

## Run it

`pip install mujoco numpy scipy`, then `python stack.py bends 0.0002 0.001 0.004 0.01 0.025`, `./sweep.sh` (132 piles, about 15 minutes on seven busy cores), `./big.sh` (12 larger ones, about 15 more) and `python analyse.py`. The picture: `blender -b --python picture.py -- 20 1400 out.png runs/straight_0_2.npz runs/walk_0.025_2.npz runs/arc_0.025_2.npz`.

Crooked logs in simulated stacks are not new: de Miguel-Díez and others stacked models of measured Scots pine logs (*Forests* 12, 238, 2021) and found that more crookedness makes a bigger stack. The physics engine is MuJoCo.

searched: Dec 25 2026, web -- "stacked wood solid volume log crookedness bow simulation", "freely rotating chain contour length end-to-end distance python"; GitHub "tortuous rods", "log stack mujoco". I did not find one bend compared with many at equal tortuosity, after that short look.
