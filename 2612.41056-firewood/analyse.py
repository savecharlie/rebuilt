#!/usr/bin/env python3
"""runs/*.json -> the table in the README. Builds on nothing but numpy; the curve is eq. (6) of the paper."""
import glob, json, collections
import numpy as np
R = collections.defaultdict(dict)
for p in glob.glob("runs/*.json"):
    d = json.load(open(p)); R[d["kind"], d["excess"]][d["seed"]] = d
curve = lambda x: 1 - (np.exp(-.304 * x) if x <= .91 else np.exp(-.304 * .91 * (x / .91) ** .55))
# What their law predicts for THIS box (6 x 6 log-widths; it was fitted from 5 to 20). Table S3, and 0.682 for straight logs in theirs.
def box(e, side):
    a = max(.0213, .132 * e**.272); c = max(.0266, .060 * np.log(104 / 15) * e**.234) if e else .0266
    return 1 - a / side + c / side
f_inf = .682 / box(0, 2 / 3)
expect = lambda e: f_inf * (1 - curve(15 * np.sqrt(e))) * box(e, .4)
f = lambda k, e: np.array([v["f"] for v in R[k, e].values()])
sem = lambda a: a.std(ddof=1) / np.sqrt(len(a)) if len(a) > 1 else np.nan
s = f("straight", 0.0)
print(f"straight: n={len(s)} f={s.mean():.3f}±{sem(s):.3f} (their law: {expect(0):.3f}) contacts={np.nanmean([v['Z'] for v in R['straight',0.0].values()]):.2f}")
print("excess     x    their law   many bends     one bend      one - many, log for log      contacts many/one")
for e in sorted({e for k, e in R if e}):
    w, a = R["walk", e], R["arc", e]; both = sorted(set(w) & set(a))
    if len(both) < 2: continue
    W, A = f("walk", e), f("arc", e); d = np.array([a[i]["f"] - w[i]["f"] for i in both])
    t = np.mean([w[i]["tau"] for i in both]); z = [np.nanmean([q["Z"] for q in r.values()]) for r in (w, a)]
    print(f"{e:<8} {15*np.sqrt(t):4.2f}   {expect(t):.3f}      {W.mean():.3f}±{sem(W):.3f}  {A.mean():.3f}±{sem(A):.3f}   {d.mean():+.3f}±{sem(d):.3f} ({(d>0).sum()} of {len(d)} fuller)    {z[0]:.1f} / {z[1]:.1f}")
print("deepest overlap, log-widths:", max(v["overlap_D"] for r in R.values() for v in r.values()))

# How the bent logs end up lying. bow = the sideways offset of the middle from the end-to-end line.
# "same way": the bow of a log and of its nearest neighbour point to the same side (chance 0.50).
print("\nwhich way the bow points      hanging  humped   nearest neighbour bends the same way")
for k, name in (("walk", "many bends"), ("arc", "one bend")):
    for e in sorted({e for q, e in R if q == k}):
        up, per = [], []
        for sd in R[k, e]:
            z = np.load(f"runs/{k}_{e}_{sd}.npz", allow_pickle=True)
            P = [np.vstack([np.array(a, float)[:1], np.array(b, float)]) for a, b in zip(z["a"], z["b"])]
            B = np.array([p[np.argmin(np.abs(p[:, 1] - p[[0, -1], 1].mean()))] - (p[0] + p[-1]) / 2 for p in P])[:, [0, 2]]
            B /= np.linalg.norm(B, axis=1)[:, None]; up += list(B[:, 1])
            C = np.array([p.mean(0)[[0, 2]] for p in P])
            D = np.linalg.norm(C[:, None] - C[None], axis=2) + np.eye(len(C)) * 1e9
            per.append(((B * B[D.argmin(1)]).sum(1) > 0).mean())
        up = np.array(up); per = np.array(per)
        print(f"{name:<11} {e:<8}         {np.mean(up<-.7):.2f}     {np.mean(up>.7):.2f}     {per.mean():.2f}±{sem(per):.2f}   ({len(up)} logs)")

B = {(d["kind"], d["seed"]): d["f"] for d in (json.load(open(p)) for p in glob.glob("big/*.json"))}
if B:
    n = [s for s in range(1, 99) if ("arc", s) in B and ("walk", s) in B]
    w, a = (np.array([B[k, s] for s in n]) for k in ("walk", "arc")); d = a - w
    print(f"\ntheir reference box, 0.025, {len(n)} pairs: many {w.mean():.3f}±{sem(w):.3f} (they print 0.431)   one {a.mean():.3f}±{sem(a):.3f}   one - many {d.mean():+.3f}±{sem(d):.3f} ({(d>0).sum()} fuller)")
