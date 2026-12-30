"""Two species, one food, in the chemostat as it's usually written, with plain round numbers:
    S' = D (Sin - S) - f1(S) x1 - f2(S) x2,   x1' = (f1(S) - d1) x1,   x2' = (f2(S) - d2) x2
Both f start at 0 and rise for ever. Yields are constant, nothing is driven from outside, and the removal rates differ.
  python3 tank.py check    the rules of the conjecture, one by one
  python3 tank.py starts   many starting points, two unrelated solvers: who is left?
  python3 tank.py loop     the closed orbit and its two multipliers"""
import sys, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
D, Sin, d1, d2 = .01, 101., 110., 220.
sig = lambda x: 1/(1 + np.exp(-np.clip(x, -700, 700)))
def raw2(S): u = S - 1; return d2 - 3.2 + .6*u + 1.65*sig(u/.03) + 3*sig((u + .145)/.03)
def raw1(S): return d1 + S - 1
def dn(f, S, h=1e-6): return (f(S + h) - f(S - h))/(2*h)
LOW = .4                                             # below this the curves bend down to 0, as Shi and Wu's (7.3) do
def close(f):
    b, m = f(LOW), dn(f, LOW)
    return lambda S: np.where(S >= LOW, f(S), m*S + 2*(b - LOW*m)/LOW**2*(LOW*S - S*S/2))
f1, f2 = close(raw1), close(raw2)
def field(t, y):                                     # biomass as logarithms, so nothing can go below nothing by rounding
    S, a, b = y; F, G = float(f1(S)), float(f2(S)); return [D*(Sin - S) - F*np.exp(a) - G*np.exp(b), F - d1, G - d2]
def jac(t, y):
    S, a, b = y; F, G, p, q = float(f1(S)), float(f2(S)), float(dn(f1, S)), float(dn(f2, S)); A, B = np.exp(a), np.exp(b)
    return [[-D - p*A - q*B, -F*A, -G*B], [p, 0, 0], [q, 0, 0]]
l1, l2 = brentq(lambda S: f1(S) - d1, .5, 5), brentq(lambda S: f2(S) - d2, .5, 5)
def start(s, p, w): P = D*(Sin - 1); return [s, np.log((1 - w)*P/d1) + p, np.log(w*P/d2)]
def back(a, b, tight=True):
    k = dict(method='DOP853', rtol=1e-12, atol=1e-14); s = solve_ivp(field, (0, .3), [1, a, b], **k)
    ev = lambda t, y: y[0] - 1; ev.direction, ev.terminal = -1, True
    r = solve_ivp(field, (.3, 60), s.y[:, -1], events=ev, **k); return r.t_events[0][0], r.y_events[0][0][1:], np.c_[s.y, r.y]
def one(job):
    y0, how, T = job; k = dict(method='DOP853', rtol=1e-9, atol=1e-11) if how == 'explicit' else dict(method='BDF', rtol=1e-8, atol=1e-10, jac=jac)
    dead = lambda t, y: min(y[1], y[2]) + 45; dead.terminal = True
    s = solve_ivp(field, (0, T), y0, events=dead, dense_output=False, t_eval=None, **k); n = s.t > s.t[-1] - 13
    return (s.t[-1], s.y[0][n].min(), s.y[0][n].max(), np.exp(s.y[1][n]).min()*d1, np.exp(s.y[2][n]).min()*d2, s.y[1, -1], s.y[2, -1])
if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'check':
        S = np.r_[np.linspace(0, .4, 4001), np.linspace(.4, 2, 160001), np.linspace(2, Sin, 20001)]
        for n, f, d, l in (('f1', f1, d1, l1), ('f2', f2, d2, l2)): v = f(S); print(f'{n}(0) = {float(f(0.)):.3g}, always rising: {bool((np.diff(v[S>=0])[np.diff(S)>0] > 0).all())}, slope {(np.diff(v)[np.diff(S)>0]/np.diff(S)[np.diff(S)>0]).min():.3f} at the least, breaks even at S = {l:.6f}, below Sin: {l < Sin}')
        print('slopes either side of the join:', *(f'{float((f(LOW) - f(LOW - 1e-7))/1e-7):.4f} {float((f(LOW + 1e-7) - f(LOW))/1e-7):.4f}' for f in (f1, f2)))
        print('the conjecture says only species', 1 if l1 < l2 else 2, 'is left')
    if m == 'loop':
        q = np.array(start(1, .25, .08)[1:])
        for _ in range(400): t, q, _y = back(*q)
        t, r, y = back(*q); h = 1e-5; P = np.c_[(back(q[0] + h, q[1])[1] - back(q[0] - h, q[1])[1])/(2*h), (back(q[0], q[1] + h)[1] - back(q[0], q[1] - h)[1])/(2*h)]; e = np.linalg.eigvals(P)
        print(f'closes to {abs(r - q).max():.1e} after {t:.5f}; S {y[0].min():.4f} to {y[0].max():.4f}; d1 x1 {d1*np.exp(y[1].min()):.4f} to {d1*np.exp(y[1].max()):.4f}; d2 x2 {d2*np.exp(y[2].min()):.4f} to {d2*np.exp(y[2].max()):.4f}\nmultipliers {np.round(e, 5)}, size {np.round(abs(e), 5)}; at S = 1 log x1, log x2 = {q.tolist()}')
    if m == 'starts':
        from multiprocessing import Pool
        G = [(s, p, w) for s in (.75, 1., 1.3) for p in (0., .3) for w in (.02, .05, .1, .2, .5)]
        with Pool(5) as pool: A = pool.map(one, [(start(*g), h, 2500.) for g in G for h in ('explicit', 'BDF')], chunksize=1)
        both = 0
        for i, g in enumerate(G):
            r = [A[2*i], A[2*i + 1]]; who = ['both' if min(x[5], x[6]) > -20 else 'only 2' if x[5] < x[6] else 'only 1' for x in r]; both += who[0] == 'both'
            print(f'S {g[0]:.2f}, push {g[1]:.1f}, share of 2 {g[2]:.2f}: {who[0]:7s}{who[1]:7s} S {r[0][1]:.4f}-{r[0][2]:.4f} | {r[1][1]:.4f}-{r[1][2]:.4f}   least of each {r[0][3]:.4f} {r[0][4]:.4f}')
        print(both, 'of', len(G), 'starts keep both')
