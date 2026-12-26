#!/usr/bin/env python3
"""Lay crooked logs into a box one at a time and measure how full it gets.

Rebuild of Alves, Rangel & Morais, arXiv:2612.41056 (Dec 24 2026), reference box, S/D = 15,
plus the case they name and leave open: a log bent in ONE arc, not at many points.

    stack.py KIND EXCESS SEED [OUT.npz]     KIND = straight | walk | arc

An arc batch is paired with the walk batch of the same seed: log for log the same length,
girth, taper and tortuosity. Only where the bend sits differs. cm, g, s throughout.
"""
import sys, json, time
import numpy as np, mujoco
from scipy.optimize import brentq

S0, D0, G, MU = 150.0, 10.0, 981.0, 0.6
SEG = 10.0
import os
W = float(os.environ.get("BOX_D", 10)) * D0          # 10 log-diameters = their reference box
TARGET = W


def walk(n, ds, dth, rng):
    t = np.array([0., 1., 0.]); pts = [np.zeros(3)]
    for i in range(n):
        if i:
            a = np.cross(t, [1., 0, 0] if abs(t[0]) < .9 else [0, 0, 1.]); a /= np.linalg.norm(a)
            b = np.cross(t, a); p = rng.uniform(0, 2 * np.pi)
            t = np.cos(dth) * t + np.sin(dth) * (np.cos(p) * a + np.sin(p) * b); t /= np.linalg.norm(t)
        pts.append(pts[-1] + ds * t)
    return np.array(pts)


def arc(n, ds, tau):
    if tau <= 1 + 1e-12:
        return np.stack([np.zeros(n + 1), np.arange(n + 1) * ds, np.zeros(n + 1)], 1)
    f = lambda d: n * np.sin(d / 2) / np.sin(n * d / 2) - tau
    d = brentq(f, 1e-7, 1.9 * np.pi / n)
    a = np.arange(n) * d
    return np.vstack([np.zeros(3), np.cumsum(ds * np.stack([np.sin(a), np.cos(a), 0 * a], 1), 0)])


def tort(p, S):
    return S / np.linalg.norm(p[-1] - p[0])


def bend_for(excess, n):
    """Bend angle whose walks have this mean excess (their Appendix A, by bisection)."""
    if excess == 0:
        return 0.0
    r = np.random.default_rng(1)
    seeds = r.integers(1 << 31, size=400)
    m = lambda d: np.mean([tort(walk(n, 1., d, np.random.default_rng(s)), n) for s in seeds]) - 1 - excess
    return brentq(m, 1e-4, 0.9, xtol=1e-5)


def bends(excess, lo, hi):
    """bend_for() for every log length, kept in bends.json because it is slow."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bends.json")
    try:
        have = json.load(open(path))
    except FileNotFoundError:
        have = {}
    if str(excess) in have:
        return {int(n): v for n, v in have[str(excess)].items()}
    return {n: bend_for(excess, n) for n in range(lo, hi + 1)}


def rx(axis, a):
    c, s = np.cos(a), np.sin(a)
    x, y, z = axis
    K = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + s * K + (1 - c) * K @ K


def make(kind, excess, rng, bend, M=400):
    """All the logs, end-to-end line along +y, centred; nodes, radii, true volume."""
    out = []
    tn = lambda m: m * (1 + 0.1 * next(v for v in iter(rng.standard_normal, None) if abs(v) < 3))
    for _ in range(M):
        S, D1, A = tn(S0), tn(D0), rng.uniform(.005, .015)
        n = max(3, round(S / SEG)); ds = S / n
        wseed = int(rng.integers(1 << 31))
        yaw, roll, flip = np.radians(rng.uniform(-5, 5)), rng.uniform(0, 2 * np.pi), rng.random() < .5
        p = walk(n, ds, bend[n] if kind != "straight" else 0, np.random.default_rng(wseed))
        tau = tort(p, S)
        if kind == "arc":
            p = arc(n, ds, tau)
        p = p - p[0]
        u = p[-1] / np.linalg.norm(p[-1]); y = np.array([0, 1., 0])
        v = np.cross(u, y); s = np.linalg.norm(v)
        if s > 1e-12:
            p = p @ rx(v / s, np.arctan2(s, u @ y)).T
        R = rx(np.array([0, 0, 1.]), yaw + (np.pi if flip else 0)) @ rx(y, roll)
        p = p @ R.T
        p -= (p.min(0) + p.max(0)) / 2
        D2 = D1 - A * S
        r = np.interp((np.arange(n) + .5) / n, [0, 1], [D1 / 2, D2 / 2])
        out.append(dict(p=p, r=r, tau=tau, S=S, V=np.pi * S / 12 * (D1**2 + D1 * D2 + D2**2)))
    return out


def capsules(p, r):
    a, b = p[:-1].copy(), p[1:].copy()
    for q, o, k in ((a, b, 0), (b, a, -1)):
        d = o[k] - q[k]; q[k] += d / np.linalg.norm(d) * r[k]
    return a, b


def beads(a, b, r, step):
    P, R = [], []
    for x, y, q in zip(a, b, r):
        m = max(2, int(np.ceil(np.linalg.norm(y - x) / step)) + 1)
        P.append(x + np.linspace(0, 1, m)[:, None] * (y - x)); R.append(np.full(m, q))
    return np.vstack(P), np.concatenate(R)


def reach(p, r):
    """How far the flat end faces stick out along the box: (lowest y, highest y)."""
    out = []
    for e, i, q in ((p[0], p[1], r[0]), (p[-1], p[-2], r[-1])):
        u = (e - i) / np.linalg.norm(e - i); s = q * np.sqrt(max(0, 1 - u[1]**2)); out += [e[1] - s, e[1] + s]
    return min(out), max(out)


def xml(rods, depth):
    b = []
    for a, c, r, p in rods:
        g = "".join('<geom type="capsule" fromto="%.6f %.6f %.6f %.6f %.6f %.6f" size="%.6f"/>' % (*x, *y, q)
                    for x, y, q in zip(a, c, r))
        for e, i, q in ((p[0], p[1], r[0]), (p[-1], p[-2], r[-1])):
            k = e + (i - e) / np.linalg.norm(i - e) * q
            g += '<geom type="cylinder" fromto="%.6f %.6f %.6f %.6f %.6f %.6f" size="%.6f"/>' % (*e, *k, q)
        b.append(f"<body><freejoint/>{g}</body>")
    return f"""<mujoco><compiler inertiafromgeom="true"/><size memory="200M"/>
<option timestep="0.002" gravity="0 0 -{G}" cone="elliptic"><flag energy="disable"/></option>
<default><geom friction="{MU} 0 0" condim="3" solref="0.004 1" density="0.8"/></default><worldbody>
<geom type="plane" size="500 500 1"/>
<geom type="plane" pos="0 0 0" zaxis="1 0 0" size="500 500 1"/><geom type="plane" pos="{W} 0 0" zaxis="-1 0 0" size="500 500 1"/>
<geom type="plane" pos="0 0 0" zaxis="0 1 0" size="500 500 1"/><geom type="plane" pos="0 {depth} 0" zaxis="0 -1 0" size="500 500 1"/>
{''.join(b)}</worldbody></mujoco>"""


def height(P, R, cut, y0, y1, step=S0 / 60):
    X, Y = np.meshgrid(np.arange(step / 2, W, step), np.arange(y0 + step / 2, y1, step), indexing="ij")
    H = np.zeros(X.shape)
    for p, r, (lo, hi) in zip(P, R, cut):
        d2 = r * r - (X - p[0])**2 - (Y - p[1])**2
        k = (d2 > 0) & (Y >= lo) & (Y <= hi)      # nothing beyond the sawn face
        H[k] = np.maximum(H[k], p[2] + np.sqrt(d2[k]))
    return H.mean()


def run(kind, excess, seed, target=TARGET, log=None):
    rng = np.random.default_rng(seed)
    lo, hi = max(3, round(.7 * S0 / SEG)), round(1.3 * S0 / SEG)
    bend = bends(excess, lo, hi)
    logs = make(kind, excess, rng, bend)
    depth = max(np.ptp(reach(l["p"], l["r"])) for l in logs) + .013 * S0
    rods, qpos, worst, steps, world = [], np.zeros(0), 0., 0, []
    t0 = time.time()
    for k, L in enumerate(logs):
        a, b = capsules(L["p"], L["r"])
        B, BR = beads(L["p"][:-1], L["p"][1:], L["r"], 2.0)
        half = np.max(np.abs(B[:, 0]) + BR)
        yc = depth - .002 * S0 - reach(L["p"], L["r"])[1]
        slot = (W - 2 * half) / 15
        cx = half + slot * (np.arange(15) + .5 + rng.uniform(-.5, .5, 15) * .999)
        hs = []
        if world:
            WP = np.vstack([w[0] for w in world]); WR = np.concatenate([w[1] for w in world])
        for x in cx:
            z = (BR - B[:, 2]).max()
            if world:
                dx = B[:, 0][:, None] + x - WP[:, 0]; dy = B[:, 1][:, None] + yc - WP[:, 1]
                q = (BR[:, None] + WR)**2 - dx**2 - dy**2
                i, j = np.nonzero(q > 0)
                if len(i):
                    z = max(z, (WP[j, 2] + np.sqrt(q[i, j]) - B[i, 2]).max())
            hs.append(z)
        hs = np.array(hs); c = rng.choice(np.nonzero(hs < hs.min() + S0 / 150)[0])
        rods.append((a, b, L["r"], L["p"]))
        m = mujoco.MjModel.from_xml_string(xml(rods, depth)); d = mujoco.MjData(m)
        qpos = np.concatenate([qpos, [cx[c], yc, hs[c] + S0 / 150, 1, 0, 0, 0]])
        d.qpos[:] = qpos
        v_ok, w_ok = 1e-2 * np.sqrt(G * D0), 1e-2 * np.sqrt(G / D0)
        nmin, nmax = int(2 * np.sqrt(D0 / G) / .002), int(40 * np.sqrt(D0 / G) / .002)
        for i in range(nmax):
            mujoco.mj_step(m, d)
            if i >= nmin and i % 10 == 0:
                v = d.qvel.reshape(-1, 6)
                if np.linalg.norm(v[:, :3], axis=1).max() < v_ok and np.linalg.norm(v[:, 3:], axis=1).max() < w_ok:
                    break
        steps += i + 1
        qpos = d.qpos.copy()
        if not np.isfinite(qpos).all():
            raise SystemExit("blew up")
        worst = max(worst, -min(d.contact.dist.min(), 0) if d.ncon else 0)
        mujoco.mj_forward(m, d)
        world = []
        for n, (ra, rb, rr, rp) in enumerate(rods):
            R = d.xmat[n + 1].reshape(3, 3); o = d.xpos[n + 1]
            q = rp @ R.T + o
            world.append((*beads(q[:-1], q[1:], rr, 2.0), reach(q, rr)))
        if k >= 8 or (k + 1) % 8 == 0:
            P = np.vstack([w[0] for w in world]); RR = np.concatenate([w[1] for w in world])
            y0, y1 = min(w[2][0] for w in world), max(w[2][1] for w in world)
            H = height(P, RR, [w[2] for w in world for _ in w[1]], y0, y1)
            if log and (k + 1) % 10 == 0:
                print(f"  {k+1} logs, mean height {H:.1f}, {steps} steps, {time.time()-t0:.0f} s", file=log, flush=True)
            if H >= target:
                break
    V = sum(l["V"] for l in logs[:len(rods)])
    # contacts per log in the bulk: distinct places, points closer than 1.5 segments merged
    pairs = {}
    gb = m.geom_bodyid
    for ct in d.contact:
        i, j = sorted((gb[ct.geom1], gb[ct.geom2]))
        if i > 0 and ct.dist < 1e-3: pairs.setdefault((i, j), []).append(ct.pos.copy())
    places = {k: 1 + int((np.diff(np.sort(np.array(v)[:, 1])) > 1.5 * SEG).sum()) for k, v in pairs.items()}
    z = np.array([np.average(w[0][:, 2]) for w in world]); xx = np.array([np.average(w[0][:, 0]) for w in world])
    bulk = [i for i in range(len(rods)) if 1.5 * D0 < z[i] < H - 1.5 * D0 and 1.5 * D0 < xx[i] < W - 1.5 * D0]
    Z = np.mean([sum(c for p, c in places.items() if i + 1 in p) for i in bulk]) if bulk else np.nan
    ends = [(ra @ d.xmat[n + 1].reshape(3, 3).T + d.xpos[n + 1], rb @ d.xmat[n + 1].reshape(3, 3).T + d.xpos[n + 1], rr)
            for n, (ra, rb, rr, _) in enumerate(rods)]
    return dict(kind=kind, excess=excess, seed=seed, f=V / (W * (y1 - y0) * H), H=H, logs=len(rods),
                tau=float(np.mean([l["tau"] for l in logs[:len(rods)]]) - 1), Z=float(Z), overlap_D=worst / D0,
                steps=steps, sec=round(time.time() - t0)), ends


if __name__ == "__main__":
    if sys.argv[1] == "bends":      # stack.py bends EXCESS...  -> bends.json
        from concurrent.futures import ProcessPoolExecutor
        E, N = [float(x) for x in sys.argv[2:]], range(10, 21)
        with ProcessPoolExecutor(5) as p:
            v = list(p.map(bend_for, [e for e in E for _ in N], [n for _ in E for n in N]))
        json.dump({str(e): {n: v[i * len(N) + k] for k, n in enumerate(N)} for i, e in enumerate(E)},
                  open("bends.json", "w"))
        sys.exit()
    kind, ex, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    res, ends = run(kind, ex, seed, log=sys.stderr)
    print(json.dumps(res), flush=True)
    if len(sys.argv) > 4:
        np.savez_compressed(sys.argv[4], a=np.array([e[0] for e in ends], dtype=object),
                            b=np.array([e[1] for e in ends], dtype=object), r=np.array([e[2] for e in ends], dtype=object))
