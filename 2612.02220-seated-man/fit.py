"""Does the sky's own clock predict which part of the man the star is over?  No star is identified.

For half month c and hour n the sidereal time is known up to ONE unknown, lam0, the sun's longitude on Thoth 1:
night runs from sun 18 deg down to sun 18 deg down, in twelve equal parts (Zagorac & Symons, their factors 4, 5).
Each star j gets one free number, its own transit time. Then  position = k * (sidereal time - transit_j) + error.
k < 0 means stars go from the text's LEFT to its RIGHT.  1/|k| is the time between neighbouring positions.
"""
import math, sys
import numpy as np
from tables import rows
PHI, EPS = math.radians(25.7), math.radians(23.86)      # Luxor; obliquity about 1300 BC

def sun(lam):
    l = math.radians(lam); return math.degrees(math.atan2(math.sin(l) * math.cos(EPS), math.cos(l))) / 15 % 24, math.asin(math.sin(EPS) * math.sin(l))

def lst(lam, n, dip=18.0):
    """sidereal hours at the end of hour n (0 = beginning of night), sun at longitude lam at midnight"""
    ra, d = sun(lam)
    H = math.degrees(math.acos((math.sin(math.radians(-dip)) - math.sin(PHI) * math.sin(d)) / (math.cos(PHI) * math.cos(d)))) / 15
    night = 24 - 2 * H
    return ra + 12 + (n / 12 - .5) * night * 1.00274, night

def design(data, lam0, dip=18.0):
    t = np.array([lst(lam0 + x["col"] * 15 * 0.98565, x["hour"], dip)[0] for x in data])
    s = np.array([x["star"] for x in data]); u = np.empty(len(t))
    for j in set(s):
        m = s == j; z = np.exp(2j * np.pi * t[m] / 24).mean(); u[m] = (t[m] - np.angle(z) * 24 / 2 / np.pi + 12) % 24 - 12; u[m] -= u[m].mean()
    return u * 60, s                       # minutes, each star measured from its own mean

def fit(data, lam0, dip=18.0):
    x, s = design(data, lam0, dip); y = np.array([d["pos"] for d in data], float)
    for j in set(s): y[s == j] -= y[s == j].mean()
    k = (x * y).sum() / (x * x).sum(); r = y - k * x
    return k, 1 - (r * r).sum() / (y * y).sum(), x, y, s

if __name__ == "__main__":
    data = [r for r in rows() if r["ok"]]
    cnt = {j: sum(d["star"] == j for d in data) for j in {d["star"] for d in data}}
    data = [d for d in data if cnt[d["star"]] >= 3]
    print(len(data), "entries,", len({d['star'] for d in data}), "stars with three or more")
    best = []
    for lam0 in range(0, 360, 5):
        k, r2, x, y, s = fit(data, lam0); best.append((r2, lam0, k, x.std()))
    for r2, lam0, k, sd in sorted(best, reverse=True)[:8]: print(f"lam0 {lam0:3d}  R2 {r2:.3f}  k {k*10:+.3f} per 10 min  -> {1/abs(k):5.1f} min per position; spread of x {sd:.1f} min")
    print("worst:", [(b[1], round(b[0], 3)) for b in sorted(best)[:3]])
