"""When did they start counting, how dark was it, and how long does a star take from one body part to the next?

sidereal time of the entry = transit(star) + w * position + (how late or early they looked)
Two unknowns enter through the left side, the sun's longitude on Thoth 1 (lam0) and its depth below the horizon at the first and
last count (dip). They are scanned; everything else is linear, so one projection serves the whole grid.
Builds on fit.py. decanOpy (known stars) and Walker's notebooks (histograms) don't do this."""
from fit import *

def usable(least=3, only=None):
    d = [r for r in rows() if r["ok"] and (only is None or only(r))]; c = {j: sum(x["star"] == j for x in d) for j in {x["star"] for x in d}}
    return [x for x in d if c[x["star"]] >= least]

def grid(data, dips, lams, dawn=None, year=0.98565):
    """columns: one per (dip, lam0). minutes of sidereal time, unwrapped star by star"""
    c = np.array([d["col"] for d in data]); n = np.array([d["hour"] for d in data]); s = np.array([d["star"] for d in data]); keys, X = [], []
    for dip in dips:
        for l in lams:
            L = np.radians(l + c * 15 * year); ra = np.degrees(np.arctan2(np.sin(L) * np.cos(EPS), np.cos(L))) / 15; dec = np.arcsin(np.sin(EPS) * np.sin(L))
            H = lambda a: np.degrees(np.arccos((np.sin(np.radians(-a)) - np.sin(PHI) * np.sin(dec)) / (np.cos(PHI) * np.cos(dec)))) / 15
            a, b = H(dip), 24 - H(dip if dawn is None else dawn); t = ra + a + (b - a) * n / 12 * 1.00274
            for j in np.unique(s):
                m = s == j; z = np.angle(np.exp(2j * np.pi * t[m] / 24).mean()) * 24 / 2 / np.pi; t[m] = (t[m] - z + 12) % 24 - 12
            X.append(t * 60); keys.append((dip, l))
    return np.array(X).T, keys

def nuisance(data, pos=True, hours=False):
    s = np.array([d["star"] for d in data]); Z = [(s == j).astype(float) for j in np.unique(s)]
    if hours: n = np.array([d["hour"] for d in data]); Z += [(n == h).astype(float) for h in range(1, 13)]
    if pos: Z.append(np.array([d["pos"] for d in data], float))
    return np.array(Z).T

def scan(X, Z, wt=None):
    """rms lateness for every grid column, and w (the last column of Z)"""
    q = np.ones(len(X)) if wt is None else np.sqrt(wt); A = Z * q[:, None]; Y = X * q[:, None]; B, *_ = np.linalg.lstsq(A, Y, rcond=1e-9)
    R = Y - A @ B; return np.sqrt((R * R).sum(0) / ((q > 0).sum() - np.linalg.matrix_rank(A))), B[-1]

def boot(X, Z, keys, col, N=300, seed=7):
    rng = np.random.default_rng(seed); C = np.unique(col); out = []
    for _ in range(N):
        m = np.bincount(rng.integers(0, len(C), len(C)), minlength=len(C)); r, w = scan(X, Z, m[np.searchsorted(C, col)].astype(float)); i = r.argmin(); out.append((*keys[i], w[i], r[i]))
    return np.array(out)

if __name__ == "__main__":
    dips, lams = np.arange(4, 23, 1.), np.arange(60, 201, 4.)
    cases = {"everything": {}, "hours free to be unequal": dict(hours=True), "heart only": dict(only=lambda r: r["pos"] == 0), "off the heart only": dict(only=lambda r: r["pos"] != 0),
             "first half of night": dict(only=lambda r: r["hour"] <= 6), "second half": dict(only=lambda r: r["hour"] >= 6), "Thoth to Mechir": dict(only=lambda r: r["col"] <= 10), "Phamenoth to Epiphi": dict(only=lambda r: r["col"] >= 12)}
    print(f"{'':26s}  n   dip       lam0          min per part   rms min")
    for name, c in cases.items():
        d = usable(only=c.get("only")); X, keys = grid(d, dips, lams); Z = nuisance(d, pos=name != "heart only", hours=c.get("hours", False)); r, w = scan(X, Z); i = r.argmin()
        K = boot(X, Z, keys, np.array([x["col"] for x in d]), 100); lo, hi = np.quantile(K, .05, 0), np.quantile(K, .95, 0)
        ws = "      -       " if name == "heart only" else f"{w[i]:4.1f} ({lo[2]:4.1f},{hi[2]:4.1f})"
        print(f"{name:26s} {len(d):3d} {keys[i][0]:3.0f} ({lo[0]:.0f},{hi[0]:.0f})  {keys[i][1]:3.0f} ({lo[1]:.0f},{hi[1]:.0f})  {ws}  {r[i]:4.1f}")
