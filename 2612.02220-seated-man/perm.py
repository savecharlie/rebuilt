"""Null: shuffle the body parts among each star's own entries (within-block permutation), search the same two unknowns
again and keep the best (max statistic, Westfall and Young). scipy.stats.permutation_test has no blocks, hence this."""
import sys
from scan import *
seed, N = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed)
data = usable(); y0 = np.array([d["pos"] for d in data], float); s = np.array([d["star"] for d in data])
X = np.array([design(data, l, d)[0] for d in np.arange(6, 21, 2.) for l in range(0, 360, 12)]); X /= np.sqrt((X * X).sum(1))[:, None]
groups = [np.flatnonzero(s == j) for j in sorted(set(s))]
def best(y):
    y = y.copy()
    for g in groups: y[g] -= y[g].mean()
    c = X @ y / np.sqrt((y * y).sum()); return c[np.abs(c).argmax()]
real = best(y0); top = []
for _ in range(N):
    y = y0.copy()
    for g in groups: y[g] = rng.permutation(y[g])
    top.append(abs(best(y)))
top = np.array(top); print(f"seed {seed}: real r {real:+.3f} (R2 {real**2:.3f}); shuffled best |r| median {np.median(top):.3f}, 99% {np.quantile(top,.99):.3f}, max {top.max():.3f}; {(top>=abs(real)).sum()} of {N} reach it")
