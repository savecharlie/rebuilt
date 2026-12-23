#!/usr/bin/env python3
"""How much can a bigger crowd raise a ceiling that is defined as a MAXIMUM?

arXiv:2612.36589 takes the thermal ceiling of a cell-hour to be the highest top of any
climb in it. A maximum of n draws rises with n even when the sky does nothing.
Inputs marked [paper] are read from 2612.36589 or its predecessor 2608.00241.
Everything about HOW climb tops scatter below the true ceiling is my assumption,
so it is swept, not chosen.
"""
import numpy as np
rng = np.random.default_rng(7)

# --- 1. crowd growth, from the two papers' totals alone
F_all, F_1724 = 156_989, 110_730          # [paper] flights 2007-2025; flights 2017-2024
S_all, S_1724 = 2_340_962, 1_470_000      # [paper] climbs, same spans
print("1. crowd per year, 2017-24 over 2007-16 (2025 assumed equal to the 2017-24 mean)")
for nm, a, b in (("flights", F_all, F_1724), ("climbs", S_all, S_1724)):
    late = b / 8; early = (a - b - late) / 10
    print(f"   {nm:8s} {early:9,.0f} -> {late:9,.0f} per year   x{late/early:.1f}")
nbar = 555_478 / 73_228                   # [paper] climbs per cell-hour, 2010-2025
print(f"   mean climbs per cell-hour, 2010-2025 summers: {nbar:.1f}\n")

# --- 2. instrument check: E[max of n uniforms] = n/(n+1) exactly
for n in (1, 5, 20):
    got = rng.random((400_000, n)).max(1).mean()
    assert abs(got - n / (n + 1)) < 2e-3, (n, got)
print("2. simulator reproduces n/(n+1) for uniform tops: ok\n")

# --- 3. rise of the mean ceiling, sky held fixed
H = 1800.0                                # m, typical summer ceiling [paper I, Fig 4]
def counts(mean, size, disp=0.7):         # overdispersed ("some bins hold hundreds"), n >= 1
    lam = rng.gamma(disp, mean / disp, size * 3)
    n = rng.poisson(lam); n = n[n > 0]
    return n[:size]
def mean_max(a, b, mean, size=200_000):
    # max of n iid Beta(a,b) = quantile at U**(1/n)
    from scipy.stats import beta
    n = counts(mean, size)
    return H * beta.ppf(rng.random(n.size) ** (1 / n), a, b).mean()
print("3. metres gained by the 'ceiling' if climbs per cell-hour multiply by k, sky unchanged")
print("   tops scatter as            k=1.25   1.5     2      3")
for nm, a, b in (("loose  Beta(2,2)", 2, 2), ("middle Beta(4,2)", 4, 2), ("tight  Beta(9,2)", 9, 2)):
    row = []
    for k in (1.25, 1.5, 2, 3):
        # hold the 2010-2025 mean at nbar: start and end straddle it
        lo = 2 * nbar / (1 + k)
        row.append(mean_max(a, b, lo * k) - mean_max(a, b, lo))
    print(f"   {nm:22s}" + "".join(f"{r:8.0f}" for r in row))

# --- 4. what the paper measured, first eight years against last eight [paper, App. A2]
print("\n4. measured gain, 2010-17 to 2018-25, all flown cells (m)")
print("   high-c  summer 215   spring 107\n   low-c   summer 146   spring  11")
print("   summer minus spring:  high-c 108   low-c 135")
print(f"   Plains fitted trend over 15 y: {5*15} +/- {3*15} m")
