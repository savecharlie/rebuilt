"""Shi and Wu's chemostat (arXiv:2612.45542), system (5.5), rebuilt; and the same with species 2's growth bent over.
  growth of species 2 minus its removal:  g(u) = eta (u + u^2 - c u^4 - mu),   u = S - 1.   c = 0 is theirs.
python3 orbit.py theirs    their Tables 2 and 3
python3 orbit.py bent      c a^2 from 0 to 0.95: is the periodic orbit a saddle, or does it attract?"""
import sys, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
K = dict(method='DOP853', rtol=1e-13, atol=1e-15)
def V(v): return np.expm1(v) - v
def g(u, eta, c): return eta*(u + u*u - c*u**4)
def ready(a, eta, c):
    """The unperturbed loop: its period, M (the mu that lets species 2 come back to where it was), and the energy balance."""
    vp = brentq(lambda v: V(v) - a*a/2, 1e-9, 3)
    ev = lambda t, y: y[0]; ev.direction = -1
    f = lambda t, y: [-np.expm1(y[1]), y[0], g(y[0], eta, c), y[0]**2]
    s = solve_ivp(f, (0, 12), [0, vp, 0, 0], events=ev, **K); i = [k for k, t in enumerate(s.t_events[0]) if t > 3][0]
    T = s.t_events[0][i]; H, A = s.y_events[0][i][2:]; m = H/T
    J = solve_ivp(lambda t, y: [-np.expm1(y[1]), y[0], g(y[0], eta, c) - m, y[0]*np.exp(y[2])], (0, T), [0, vp, 0, 0], **K).y[3, -1]
    return vp, T, m/eta, A, J
def field(y, eps, k, mu, al, be, eta, c):
    u, v, lz = y; G = g(u, eta, c) - eta*mu; z = np.exp(lz); e = np.exp(v)
    return [1 - e - eps*(k*u + al*u*e + (1 + eps*be*G)*z), u, G]
def back(v, lz, p):
    ev = lambda t, y: y[0]; ev.direction = -1
    s = solve_ivp(lambda t, y: field(y, *p), (0, 14), [0, v, lz], events=ev, **K)
    i = [k for k, t in enumerate(s.t_events[0]) if t > 3][0]; return s.t_events[0][i], s.y_events[0][i][1:], s
def solve(a, eta, c, eps, start=None):
    """Find kappa and mu so that the orbit closes; then the two multipliers of the return map."""
    vp, T, M, A, J = ready(a, eta, c); al = k0 = -J/(2*A); be = 2*al
    if J >= 0: return dict(J=J, M=M)
    F = lambda q: (lambda r: np.array([(r[0] - vp)/eps, r[1]]))(back(vp, 0., (eps, q[0]*k0, q[1]*M, al, be, eta, c))[1])
    q = np.array(start if start is not None else [1., 1.])
    for n in range(12):
        r = F(q)
        if abs(r).max() < 1e-10: break
        D = np.c_[[(F(q + h) - F(q - h))/2e-4 for h in np.eye(2)*1e-4]].T; q = q - np.linalg.solve(D, r)
    p = (eps, q[0]*k0, q[1]*M, al, be, eta, c); h = 1e-5
    P = np.c_[(back(vp + h, 0, p)[1] - back(vp - h, 0, p)[1])/(2*h), (back(vp, h, p)[1] - back(vp, -h, p)[1])/(2*h)]
    t, _, s = back(vp, 0, p)
    return dict(J=J, M=M, p=p, q=q, res=abs(r).max(), mult=np.linalg.eigvals(P), tau=t, S=(1 + s.y[0].min(), 1 + s.y[0].max()), vp=vp)
if __name__ == '__main__':
    if sys.argv[1] == 'theirs':
        for eps in (.05, .02, .01):
            r = solve(.1, .1, 0., eps); print(f"eps {eps}: kappa {r['p'][1]:.6e} mu {r['p'][2]:.6e} tau {r['tau']:.6f} S {r['S'][0]:.4f}-{r['S'][1]:.4f} multipliers {np.sort(r['mult'].real)[::-1]}", flush=True)
    else:
        a, eta = .1, .1; print('a = eta = 0.1. c a^2, then the multipliers and their sizes')
        for eps in (.01, .002):
            for ca in (0, .3, .6, .7, .8, .9, .95):
                try: r = solve(a, eta, ca/a**2, eps)
                except Exception as e: print(eps, ca, 'no orbit found:', type(e).__name__, flush=True); continue
                m = r['mult']; print(f"eps {eps} ca2 {ca:.2f}: J {r['J']:+.3e} res {r['res']:.0e} kappa/k0 {r['q'][0]:.4f} mu/M {r['q'][1]:.4f}  {m[0]:.7f} {m[1]:.7f}  sizes {abs(m[0]):.7f} {abs(m[1]):.7f}  product-1 {np.linalg.det(np.diag(m)).real-1:+.2e}", flush=True)
    if sys.argv[1] == 'bent':
        print('product of the multipliers minus 1, measured from the return map and worked out from the divergence along the loop')
        for ca in (0, .7, .8, .9):
            c = ca/a**2; r = solve(a, eta, c, .002); e, k, mu, al, be, *_ = r['p']
            s = solve_ivp(lambda t, y: field(y[:3], *r['p']) + [-e*(k + al*np.exp(y[1]) + e*be*eta*(1 + 2*y[0] - 4*c*y[0]**3)*np.exp(y[2]))], (0, r['tau']), [0, r['vp'], 0, 0], **K)
            print(f"  c a^2 {ca:.1f}: {np.prod(r['mult']).real - 1:+.3e}  {np.expm1(s.y[3, -1]):+.3e}", flush=True)
    if sys.argv[1] == 'bent':
        print('the window by hand is 2/3 < c a^2 < 1: where the average of g stops rising with the swing, and where J changes sign')
        for a in (.05, .1, .2):
            slope = lambda ca: ready(a*1.002, .1, ca/a**2)[2] - ready(a*.998, .1, ca/a**2)[2]
            print(f'  a {a}: {brentq(slope, .4, .9, xtol=1e-5):.4f} to {brentq(lambda ca: ready(a, .1, ca/a**2)[4]*1e9, .7, 1.3, xtol=1e-4):.4f}', flush=True)
