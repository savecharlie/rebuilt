#!/usr/bin/env python3
"""Does the RECORDER change the measured "climb variability"? Real logs, same air.

arXiv:2612.36589 measures variability as the standard deviation of vertical velocity
inside a climb, fix by fix. Competition tasks put ~120 pilots in the same thermals on
the same afternoon with different recorders, so differences between recorders there
cannot be the climate.

Climb detection here is mine and simpler than the authors' (they use an HMM on 30 s
windows): 30 s mean climb > 0 while turning. Their segment filters are copied.
"""
import glob, os, re, sys, pickle
import numpy as np
from multiprocessing import Pool
D = os.environ.get("IGC_DIR", "igc")
B = re.compile(rb"^B(\d\d)(\d\d)(\d\d)(\d\d)(\d{5})([NS])(\d{3})(\d{5})([EW])([AV])(-\d{4}|\d{5})(-\d{4}|\d{5})")

def read(path):
    raw = open(path, "rb").read()
    a = re.search(rb"^A([^\r\n]*)", raw, re.M); f = re.search(rb"^HFFTY[^:\r\n]*:([^\r\n]*)", raw, re.M)
    fw = re.search(rb"^HFRFW[^:\r\n]*:([^\r\n]*)", raw, re.M)
    s = lambda m: m.group(1).decode("latin1").strip() if m else ""
    R = []
    for ln in raw.split(b"\n"):
        m = B.match(ln)
        if m:
            h, mi, se, la, lam, ns, lo, lom, ew, v, p, g = m.groups()
            t = int(h)*3600 + int(mi)*60 + int(se)
            R.append((t, (int(la)+int(lam)/60000)*(1 if ns == b"N" else -1),
                      (int(lo)+int(lom)/60000)*(1 if ew == b"E" else -1), int(p), int(g)))
    if len(R) < 600: return None
    A = np.array(R, float)
    j = np.where(np.diff(A[:, 0]) < -43200)[0]
    for k in j: A[k+1:, 0] += 86400                      # UTC midnight
    keep = np.r_[True, np.diff(np.maximum.accumulate(A[:, 0])) > 0]
    return dict(A=A[keep], id=s(a), fty=s(f), fw=s(fw))

def climbs(t, x, y, z):
    """index ranges of climbs, found once on the full-rate track"""
    dt = np.median(np.diff(t)); w = max(2, int(round(15/dt)))
    n = len(t)
    if n < 6*w: return []
    i0 = np.clip(np.arange(n)-w, 0, n-1); i1 = np.clip(np.arange(n)+w, 0, n-1)
    vz = (z[i1]-z[i0])/np.maximum(t[i1]-t[i0], 1)
    # turning: over 30 s the straight-line distance is well under the path length
    path = np.r_[0, np.cumsum(np.hypot(np.diff(x), np.diff(y)))]
    straight = np.hypot(x[i1]-x[i0], y[i1]-y[i0]); L = path[i1]-path[i0]
    on = (vz > 0) & (straight < 0.7*np.maximum(L, 1)) & (L > 100)
    e = np.flatnonzero(np.diff(np.r_[0, on.astype(int), 0]))
    out = []
    for a, b in zip(e[::2], e[1::2]):
        b -= 1; T = t[b]-t[a]
        if 60 <= T <= 1800 and z[b]-z[a] >= 10 and (z[b]-z[a])/T >= .1 and np.diff(t[a:b+1]).max() <= 3*dt:
            out.append((a, b))
    return out

def sdvz(t, z, k=1):
    """the paper's two numbers, from fix-to-fix differences, keeping every k-th fix"""
    t, z = t[::k], z[::k]
    v = np.diff(z)/np.diff(t); v = v[np.abs(v) <= 10]
    return (v.mean(), v.std(ddof=1)) if len(v) > 5 else (np.nan, np.nan)

def one(path):
    r = read(path)
    if r is None: return None
    t, la, lo, p, g = r["A"].T
    x = lo*111320*np.cos(np.radians(la.mean())); y = la*110540
    dt = float(np.median(np.diff(t))); gps = g.std() > 50; baro = p.std() > 50
    if not gps: return None
    out = []
    for a, b in climbs(t, x, y, g):
        s = slice(a, b+1); row = dict(T=t[b]-t[a], gain=g[b]-g[a], t0=t[a])
        for k in (1, 2, 3, 4, 5, 10): row[f"g{k}"] = sdvz(t[s], g[s], k)
        if baro:
            for k in (1, 5): row[f"p{k}"] = sdvz(t[s], p[s], k)
        out.append(row)
    return dict(day=os.path.basename(os.path.dirname(path)), id=r["id"], fty=r["fty"], fw=r["fw"],
                dt=dt, baro=bool(baro), climbs=out)

if __name__ == "__main__":
    fs = sorted(glob.glob(D+"/*/*.igc"))
    with Pool(8) as p: R = [r for r in p.imap_unordered(one, fs, 8) if r]
    pickle.dump(R, open(D+"/climbs.pkl", "wb"))
    print(len(fs), "files,", len(R), "usable,", sum(len(r["climbs"]) for r in R), "climbs")
