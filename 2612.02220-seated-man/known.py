"""The method on made-up tables whose answer is known (the usual fake-data check; built on scan.py, nothing off the shelf knows this model).
A sky of random stars, a clock that wanders, a watcher who takes the star nearest the man.
  mode 'reads'  : the water clock says when; the watcher honestly writes which part of the man the star is over
  mode 'waits'  : the watcher calls the hour by the star; the body part written has nothing to do with how late he is
The same entries that survive in the tombs are kept, the rest are thrown away."""
import sys
from scan import *
REAL = [(r["col"], r["hour"]) for r in rows() if r["ok"]]
def make(rng, lam0, dip, w, sd, mode, nstars=44):
    ra = np.sort((np.arange(nstars) + rng.uniform(-.35, .35, nstars)) * 24 / nstars); out = []
    P = [r["pos"] for r in rows() if r["ok"]]
    for c, n in REAL:
        t = lst(lam0 + c * 15 * .98565, n, dip)[0] + rng.normal(0, sd / 60); d = ((t - ra + 12) % 24 - 12) * 60; j = np.abs(d).argmin()
        p = int(np.clip(round(d[j] / w), -3, 3)) if mode == "reads" else int(rng.choice(P)); out.append(dict(col=c, hour=n, star=f"s{j}", pos=p))
    cnt = {}; [cnt.__setitem__(o["star"], cnt.get(o["star"], 0) + 1) for o in out]; return [o for o in out if cnt[o["star"]] >= 3]
if __name__ == "__main__":
    mode, N = sys.argv[1], 24; rng = np.random.default_rng(3)
    for lam0 in (100, 144):
        for sd in (10, 20):
            g = []
            for _ in range(N):
                d = make(rng, lam0, 15., 8., sd, mode); X, keys = grid(d, np.arange(5, 24, 3.), np.arange(40, 221, 6.)); r, w = scan(X, nuisance(d)); i = r.argmin(); g.append((*keys[i], w[i], r[i]))
            m, s = np.median(g, 0), np.std(g, 0); print(f"{mode}  true lam0 {lam0}, clock wanders {sd} min: found lam0 {m[1]:.0f} +- {s[1]:.0f}, dip {m[0]:.0f} +- {s[0]:.0f} (15), min per part {m[2]:.1f} +- {s[2]:.1f} (8), rms {m[3]:.0f}")
