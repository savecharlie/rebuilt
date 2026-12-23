#!/usr/bin/env python3
"""Same day, same hills, different recorders. Each pilot-log is compared with the
Flymaster Live logs flown on the same date. GPS altitude, each log at its own fix rate."""
import glob, os, re, collections
import numpy as np
from multiprocessing import Pool
from loggers import one, D

def go(p):
    r = one(p)
    if r is None or len(r["climbs"]) < 3: return None
    m = re.search(rb"HFDTE\D*(\d{6})", open(p, "rb").read(20000)); 
    if not m: return None
    g = np.array([c["g1"] for c in r["climbs"]])
    return m.group(1).decode(), r["id"][:3], r["fty"], r["dt"], np.nanmean(g[:, 0]), np.nanmean(g[:, 1]), len(g)

if __name__ == "__main__":
    fs = glob.glob(D+"/mixed/*/*.igc")
    with Pool(8) as p: R = [r for r in p.imap_unordered(go, fs, 8) if r]
    fam = lambda i, f: ("Flymaster Live" if i == "XFM" else "Flyskyhy (iPhone)" if i == "XFH" else
                        "XCTrack (Android)" if i == "XCT" else "Naviter" if i == "XNA" else
                        "XC Tracer" if i == "XTR" else "other")
    days = collections.defaultdict(list)
    for r in R: days[r[0]].append(r)
    out = collections.defaultdict(list); null = []
    rng = np.random.default_rng(1)
    for d, L in days.items():
        fm = [r for r in L if r[1] == "XFM" and r[3] == 1]
        if len(fm) < 8: continue
        ref = np.array([(r[4], r[5]) for r in fm]); mu = ref.mean(0)
        for r in fm: null.append(np.array((r[4], r[5])) - mu)
        for r in L:
            if r[1] != "XFM": out[fam(r[1], r[2]), r[3]].append((r[4]-mu[0], r[5]-mu[1]))
    null = np.array(null)
    print(len(R), "logs on", len(days), "dates. Reference: Flymaster Live at 1 s, n =", len(null))
    print("pilot-to-pilot scatter of the reference: climb %.2f  variability %.2f m/s" % tuple(null.std(0)))
    print(f"{'recorder':20s} {'fix s':>5s} {'logs':>5s}   climb diff      variability diff   (mean +/- s.e., m/s)")
    for k, v in sorted(out.items(), key=lambda t: -len(t[1])):
        v = np.array(v)
        if len(v) < 4: continue
        se = np.maximum(v.std(0, ddof=1), null.std(0))/np.sqrt(len(v))
        print(f"{k[0]:20s} {k[1]:5.0f} {len(v):5d}   {v[:,0].mean():+.2f} +/- {se[0]:.2f}   {v[:,1].mean():+.2f} +/- {se[1]:.2f}")
