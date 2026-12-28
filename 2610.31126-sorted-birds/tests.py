"""Does sorting alone make the hierarchy fall? Reads delays.json. Three tests, written down first in PREDICTIONS.md.
The idea is de Vries, Stevens and Vervaecke 2006 (test the slope of a sorted hierarchy against chance); no package found that does it for this fit."""
import json, numpy as np
from collections import defaultdict
g = np.random.default_rng(31)
def eq2(N, B, e): p = np.exp(e * np.arange(N)); return B * (p.mean() - p)
G = np.geomspace(.005, 3, 260); SH = {N: np.array([eq2(N, 1, e) for e in G]) for N in (4, 8)}
def index(y):                                   # their Eq. 2, best B solved exactly for each steepness on a fine grid
    S = SH[len(y)]; B = np.maximum(S @ y / (S**2).sum(1), 0); k = np.argmin(((B[:, None] * S - y)**2).sum(1)); return G[k], B[k]
F = []
for o in json.load(open("delays.json")):
    T = np.array([[np.nan if v is None else v for v in r] for r in o["tau"]], float)
    if not (np.isfinite(T).sum(1) > 0).all(): continue            # a bird with no usable partner: flock left out
    t = np.nanmean(T, 1); F.append((o["round"], o["birds"], t - t.mean()))
by = defaultdict(list)
for _, _, t in F: by[len(t)].append(t)
prof = lambda L: np.mean([np.sort(t)[::-1] for t in L], 0)

print("1. SPREAD inside a flock (s)")
for N in (2, 4, 8):
    v = np.array([t.var(ddof=1) for t in by[N]]); b = np.sqrt(v[g.integers(0, len(v), (4000, len(v)))].mean(1))
    print(f"   {N} birds, {len(v)} flocks: {np.sqrt(v.mean()):.2f}   95% {np.percentile(b,2.5):.2f} to {np.percentile(b,97.5):.2f}")

print("2. DEALT AT RANDOM: birds from the real flocks of 8, put in made-up flocks, sorted and fitted the paper's way")
hat = np.concatenate([t * np.sqrt(8/7) for t in by[8]])           # undo the shrinkage from subtracting the flock's own mean
def dealt(N, k, reps):
    x = g.choice(hat, (reps, k, N)); x = x - x.mean(2, keepdims=True); return np.sort(x, 2)[:, :, ::-1].mean(1)
D = {}
for N in (4, 8):
    k = len(by[N]); o = index(prof(by[N])); big = index(dealt(N, 60000, 1)[0]); D[N] = np.array([index(y)[0] for y in dealt(N, k, 3000)])
    print(f"   {N} birds: real {o[0]:.2f} (B {o[1]:.2f}); dealt, endless flocks {big[0]:.2f} (B {big[1]:.2f}); dealt, {k} flocks, 95% {np.percentile(D[N],2.5):.2f} to {np.percentile(D[N],97.5):.2f}")
ro = index(prof(by[4]))[0] - index(prof(by[8]))[0]
print(f"   drop from 4 to 8: real {ro:.2f}; at least that big in {np.mean(D[4]-D[8] >= ro)*100:.0f}% of deals; a drop of some size in {np.mean(D[4] > D[8])*100:.0f}%")
p2 = dealt(2, len(by[2]), 3000)[:, 0]; print(f"   pairs: real lead {prof(by[2])[0]:.2f}; dealt 95% {np.percentile(p2,2.5):.2f} to {np.percentile(p2,97.5):.2f}")

print("3. SAME BIRD, DIFFERENT FLOCK: does its lead carry over?")
def carry(FF):
    v = defaultdict(list)
    for _, b, t in FF:
        for i, x in zip(b, t / np.sqrt(1 - 1/len(t))): v[i].append(x)
    n = d = 0.
    for x in v.values(): x = np.array(x); n += x.sum()**2 - (x**2).sum(); d += (len(x) - 1) * (x**2).sum()
    return n / d, len(v), sum(map(len, v.values()))
o = carry(F); nul = np.array([carry([(r, b, g.permutation(t)) for r, b, t in F])[0] for _ in range(4000)])
print(f"   correlation {o[0]:.2f} over {o[1]} birds, {o[2]} flights; shuffled inside each flock: mean {nul.mean():.2f}, 95% {np.percentile(nul,2.5):.2f} to {np.percentile(nul,97.5):.2f}, p = {np.mean(nul >= o[0]):.3f}")
