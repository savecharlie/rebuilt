# 2511.08014: three flames, and the two modes the model would not make

Wang, Yang, Chi, Zhang & Zhang, *arXiv:2511.08014* (v2, 17 Nov 2025). Three flickering methane flames in a triangle: two at the base (L, R), one at the vertex (C). They filmed nine ways of flickering together. Their model, three Stuart-Landau oscillators with delayed coupling (eqs 8-10), gave seven. They suggest the missing two need vortex physics, or a finer sweep of the parameters.

This asks the equations which. I have only the model, not their films.

![Three flames at the published death setting](relight.png)

**It gives back their cases first.** Modes III, IV and V come out of random starts at their printed settings, VI drifts as they say, and IV-2 appears, slightly unsteady (`check_published.py`). In mode I the vertex runs about 30° off the base pair in my runs.

**The death mode comes back to life.** At their printed setting for "flickering death" (K = 5, τ₁ = 3.37, τ₂ = 2.28) the dead state grows at 0.0212 per time unit. Three routes agree: the spectrum, my simulation, and JiTCDDE. It stays positive, 0.014 to 0.027, across the rounding of the printed delays. From a small start the flames look out at T = 100 (0.011) and are burning at T = 600 (0.73). That is the picture above, time running left to right. True death is easy to find elsewhere in the model, for instance at K = 3, τ₁ = 0.26, τ₂ = 0.08.

**Mode VI-2 (base pair out, vertex alight) cannot happen with one K for all three pairs.** A burning vertex keeps feeding K·Z_C into both base flames, and nothing cancels it. In 3,200 random settings the louder base flame never fell below 0.52 of the vertex.

**It appears once the vertex's coupling fades.** With the base pair at K = 2, τ₁ = 0.14, τ₂ = 0.50 and the vertex coupled at 0.1, the amplitudes are 0.04, 0.90, 0.04 (JiTCDDE agrees). That fits the experiment, where this mode shows up only when the vertex flame is far away. No vortex term was needed.

**Mode III-2 (one base flame out, the other two in antiphase) exists and is never stable.** It is an exact solution when τ₁ - τ₂ is a whole number of periods. I solved for 1,949 such waves and none is stable; the same test finds 146 stable cases of mode III. An optimiser from 96 starts got the growth rate down to 0.00002, and only as the flames themselves shrank to nothing. So I do not expect a finer sweep to find it. This one does seem to need something the model lacks.

## What I do not know

- Their run length and starting values. A shorter run would show death, as mine does at T = 100.
- A proof that III-2 is unstable. This is a search: K from -3 to 1, delays up to 5.
- Whether other cures work for III-2, such as unequal flames. I did not try.
- Whether the coupling in the real burner fades this way with distance.

## Run it

`python3 check_published.py`, then `a_death.py`, `b_nearest.py`, `c_sweep.py`, `e_chase.py`, `f_cure.py`, `picture.py`. Each takes under half a minute here. The two referees: `uv run --with jitcdde --with sympy --with numpy --with setuptools python d_referee.py` (and `g_referee_cure.py`).

Delay death in coupled oscillators is old: Reddy, Sen & Johnston, *PRL* 80, 5109 (1998). JiTCDDE is Gerrit Ansmann's.
