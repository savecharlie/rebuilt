"""From lam0 to a year, and four ways to break it. Built on scan.py; the sun comes from ephem (of-date longitude).
Thoth 1 of Nabonassar 1 was 26 Feb 747 BC (Julian), JD 1448638; every civil year earlier is 365 days earlier."""
import sys, ephem
from scan import *
from tables import STARS as STARS_
def sunlong(jd):
    t = ephem.Date(jd - 2415020); return math.degrees(ephem.Ecliptic(ephem.Sun(t), epoch=t).lon)
N = np.arange(400, 1000); LY = np.array([sunlong(1448638 - 365 * int(k) + .4) for k in N]); BC = np.array([1 - int(ephem.Date(1448638 - 365 * int(k) - 2415020).triple()[0]) if ephem.Date(1448638 - 365 * int(k) - 2415020).triple()[0] <= 0 else 0 for k in N])
if BC.min() < 1: BC = -np.array([ephem.Date(1448638 - 365 * int(k) - 2415020).triple()[0] for k in N])
def bc(l): return int(BC[np.abs((LY - l + 180) % 360 - 180).argmin()])
def lam(b): return float(LY[np.abs(BC - b).argmin()])
LAMS = np.arange(60, 201, 3.)
def run(d, dips=np.arange(5, 23, 2.), dawn=None):
    X, keys = grid(d, dips, LAMS, dawn); Z = nuisance(d); r, w = scan(X, Z); i = r.argmin(); return X, keys, Z, r, i
if __name__ == "__main__":
    part = sys.argv[1]
    if part == "year":
        print("civil years run", BC.min(), "to", BC.max(), "BC; lam0 on Thoth 1:", {b: round(lam(b)) for b in (1200, 1300, 1321, 1400, 1450, 1500, 1550)})
        d = usable(); X, keys, Z, r, i = run(d); L = np.array([k[1] for k in keys]); K = boot(X, Z, keys, np.array([x["col"] for x in d]), 400); q = lambda p: bc(np.quantile(K[:, 1], p))
        print(f"best lam0 {L[i]:.0f} = {bc(L[i])} BC; 68%: {q(.16)} to {q(.84)}; 90%: {q(.05)} to {q(.95)} BC; share of resamples at or after 1300 BC: {(K[:,1] <= lam(1300)).mean():.3f}")
        for b in (1200, 1300, 1400, 1450, 1500, 1550): m = np.abs(L - lam(b)) < 1.6; print(f"  {b} BC: rms {r[m].min():.2f} min (best {r.min():.2f})")
    if part == "leave":
        d = usable(); print("leaving out one constellation:", {f: bc(LAMS[run(d2, np.array([12., 15.]))[4] % len(LAMS)]) for f in sorted({x["star"][0] for x in d}) for d2 in [[x for x in d if x["star"][0] != f]]})
    if part == "column":
        d = usable(); print("leaving out one half month:", [bc(LAMS[run(d2, np.array([12., 15.]))[4] % len(LAMS)]) for c in sorted({x["col"] for x in d}) for d2 in [[x for x in d if x["col"] != c]]])
    if part == "rules":
        d = usable()
        for extra in (-6, -3, 3, 6):          # dawn judged darker or lighter than dusk
            r, i, dp = min(((*run(d, np.array([dp]), dp + extra)[3:], dp) for dp in np.arange(8, 21, 3.)), key=lambda t: t[0].min()); print(f"  dawn count ends {extra:+d} deg against dusk: {bc(LAMS[i])} BC, rms {r.min():.1f}")
        s = np.array([x["star"] for x in d]); Z = nuisance(d)
        for hl in np.arange(40, 66, 5.):      # hours that never change length, counted from dusk
            Y = np.empty((len(d), len(LAMS)))
            for q, l in enumerate(LAMS):
                t = np.array([lst(l + x["col"] * 15 * .98565, 0, 12.)[0] + x["hour"] * hl / 60 for x in d])
                for j in np.unique(s): m = s == j; z = np.angle(np.exp(2j * np.pi * t[m] / 24).mean()) * 24 / 2 / np.pi; Y[m, q] = ((t[m] - z + 12) % 24 - 12) * 60
            r, w = scan(Y, Z); print(f"  fixed hours of {hl:.0f} min all year: best {bc(LAMS[r.argmin()])} BC, rms {r.min():.1f}")
    if part == "sirius":                      # the only place a real star comes in, after everything else is fixed
        def body(name, ra, dec, pmra, pmdec, y):   # J2000 to the equator of date, through ephem
            b = ephem.FixedBody(); b._ra, b._dec, b._epoch = ephem.hours(ra), ephem.degrees(dec), "2000"; b._pmra, b._pmdec = pmra, pmdec
            t = ephem.Date((1 - y, 8, 1)); b.compute(t, epoch=t); return float(b.a_ra) * 12 / math.pi, math.degrees(b.a_dec)
        Y = int(sys.argv[2]); l0 = lam(Y); d = usable(); X, keys = grid(d, [15.], [l0]); r, w = scan(X, nuisance(d)); w = 5.1
        T = np.array([lst(l0 + x["col"] * 15 * .98565, x["hour"], 15.)[0] for x in d]) - w * np.array([x["pos"] for x in d]) / 60
        print(f"{Y} BC (lam0 {l0:.0f}):"); real = {n: body(n, *v, Y) for n, v in {"Sirius": ("6:45:08.9", "-16:42:58", -546.0, -1223.1), "Rigel": ("5:14:32.3", "-8:12:06", 1.3, .5), "Betelgeuse": ("5:55:10.3", "7:24:25", 27.5, 11.3), "Bellatrix": ("5:25:07.9", "6:20:59", -8.1, -12.9), "lambda Ori": ("5:35:08.3", "9:56:03", -.3, -2.9), "Alnilam": ("5:36:12.8", "-1:12:07", 1.4, -.8)}.items()}
        for j in ("O1", "O2", "D1", "D2"):
            m = np.array([x["star"] == j for x in d]); z = np.angle(np.exp(2j * np.pi * T[m] / 24).mean()) * 12 / np.pi % 24; dev = ((T[m] - z + 12) % 24 - 12) * 60
            print(f"   {STARS_[j]:16s} crosses at {int(z)}h {z%1*60:02.0f}m +- {dev.std(ddof=1)/math.sqrt(m.sum()):.0f} min  ({m.sum()} entries)")
        print("   real:", {k: f"{int(v[0])}h {v[0]%1*60:02.0f}m, dec {v[1]:+.0f}" for k, v in real.items()})
    if part == "miss":                        # how far is the tables' Sothis from Sirius on the meridian, over the same resamples?
        d = usable(); X, keys = grid(d, np.arange(9, 22, 2.), LAMS); Z = nuisance(d); col = np.array([x["col"] for x in d]); C = np.unique(col); rng = np.random.default_rng(11); st = np.array([x["star"] for x in d]); p = np.array([x["pos"] for x in d]); out = {"D1": [], "D2": []}; ls = []
        for _ in range(400):
            m = np.bincount(rng.integers(0, len(C), len(C)), minlength=len(C))[np.searchsorted(C, col)].astype(float); r, w = scan(X, Z, m); i = r.argmin(); dip, l0 = keys[i]; ls.append(l0)
            for j in out:
                q = np.flatnonzero((st == j) & (m > 0))
                if len(q): t = np.array([lst(l0 + d[k]["col"] * 15 * .98565, d[k]["hour"], dip)[0] - w[i] * p[k] / 60 for k in q]); out[j].append(60 * ((np.angle((m[q] * np.exp(2j * np.pi * (t - 4.2) / 24)).sum())) * 12 / np.pi))
        for j, v in out.items(): print(f"{STARS_[j]}: {np.median(v):+.0f} min from Sirius due south; 90% {np.quantile(v,.05):+.0f} to {np.quantile(v,.95):+.0f}; at or past due south in {np.mean(np.array(v) >= 0):.3f}")
    if part == "range":                       # the interval quoted in the README: finer grid, many resamples; argv 2 = seed
        global_l = np.arange(90, 181, 2.); d = usable(); X, keys = grid(d, np.arange(8, 21, 1.), global_l); np.save(f"/tmp/range_{sys.argv[2]}.npy", boot(X, nuisance(d), keys, np.array([x["col"] for x in d]), 1000, int(sys.argv[2])))
