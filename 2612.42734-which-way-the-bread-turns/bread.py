"""Breard's full six-degree-of-freedom throw (arXiv:2612.42734, Appendix B), written again another way: the state is
position, velocity, the symmetry axis e, and the whole angular momentum L in the fixed frame, so there is no quaternion
and no body frame. Many throws at once. x is down the line of throw, y is to the thrower's left, z is up.
Spin s > 0 is anticlockwise seen from above; a right-hander's backhand is clockwise, s < 0."""
import numpy as np
RHO, G, CR, TAU, DT = 1.225, 9.81, 1.0, 4.0, 0.006
NAAN = dict(m=.110, Ae=3.75e-3, Af=3.75e-2, cde=1.10, cdf=1.10, clm=.90, cl0=.18, ar=4/np.pi, It=.5*.5*.11*.125**2,
            Is=.5*.11*.125**2, cm=.065, cm0=-.02, sf=.062*.6, l=.25, sg=-1)
THROWN = dict(NAAN, m=.120, Ae=.2*.01, Af=.75*np.pi*.1**2*3.75e-2/(.75*np.pi*.125**2), It=.25*.12*.01, Is=.5*.12*.01, l=.20)
BAG = dict(m=.250, Ae=2.83e-3, Af=3.90e-2, cde=.55, cdf=1.0, clm=.25, cl0=0., ar=10.83, It=.25*.65**2/12,
           Is=.5*.25*.03**2, cm=.010, cm0=0., sf=.019, l=.65, sg=1)
MOMENTS = {'Potts': (-.02, .13), 'Hummel': (-.08, .43), 'Stilley': (-.05, .25), 'positive': (.004, .06), 'flat disc': (0., .13)}
def dot(a, b): return (a*b).sum(1, keepdims=True)

def deriv(b, v, e, L):
    s = np.sqrt(dot(v, v)); u = v/s; c = dot(u, e); w = e - c*u; wn = np.sqrt(dot(w, w)) + 1e-12
    q = .5*RHO*s*s; lift = (2*b['sg']*b['clm']*c + b['cl0'])
    cl2 = (lift*wn)**2; c2 = c*c; along = c2 if b['sg'] > 0 else 1 - c2
    cda = b['Ae']*b['cde']*along + b['Af']*b['cdf']*(1 - along) + b['Af']*cl2/(np.pi*b['ar'])
    F = q*b['Af']*lift*w - q*cda*u
    a = F/b['m']; a[:, 2] -= G
    M = q*b['Af']*b['l']*(2*b['sg']*b['cm']*c + b['cm0']/wn)*np.cross(u, e)
    Le = dot(L, e); om = (L - Le*e)/b['It']; on = np.sqrt(dot(om, om))
    M = M - .5*RHO*CR*b['Af']*(b['l']/2)**3*on*om - (Le/TAU)*e
    return v, a, np.cross(om, e), M

def fly(b, v0, el, az, pitch, rate, spin, bank=0., rng=None, dt=DT, tmax=12., wind=None):
    """Everything in SI and radians. Returns distance along the line, distance to the left, and time in the air.
    wind = (along x, to the left) in m/s, steady: solved riding along with the air, then carried back to the ground."""
    n = len(v0); O = np.zeros(n); el, az, pitch, rate, spin, bank = [np.broadcast_to(np.asarray(k, float), n) for k in (el, az, pitch, rate, spin, bank)]
    f = np.c_[np.cos(az), np.sin(az), O]; left = np.c_[-np.sin(az), np.cos(az), O]; up = np.c_[O, O, O+1]
    v = v0[:, None]*(np.cos(el)[:, None]*f + np.sin(el)[:, None]*up)
    if wind is not None: v = v - np.array([wind[0], wind[1], 0.])
    nose = np.cos(pitch)[:, None]*f + np.sin(pitch)[:, None]*up
    top = np.cross(nose, left)
    e = nose if b['sg'] > 0 else np.cos(bank)[:, None]*top + np.sin(bank)[:, None]*left     # bank > 0: the lift leans left
    L = b['Is']*spin[:, None]*e - b['It']*rate[:, None]*left
    x = np.c_[O, O, O+1.8]; out = np.full((n, 3), np.nan); live = np.arange(n); t = 0.
    while len(live) and t < tmax:
        S = (x, v, e, L); k1 = deriv(b, *S[1:])
        k2 = deriv(b, *[p + dt/2*k for p, k in zip(S[1:], k1[1:])]); k3 = deriv(b, *[p + dt/2*k for p, k in zip(S[1:], k2[1:])])
        k4 = deriv(b, *[p + dt*k for p, k in zip(S[1:], k3[1:])])
        N = [p + dt/6*(a + 2*c + 2*d + g) for p, a, c, d, g in zip(S, k1, k2, k3, k4)]
        N[2] = N[2]/np.sqrt(dot(N[2], N[2]))
        if rng is not None:
            sp = np.sqrt(dot(N[1], N[1])); z = rng.standard_normal((len(live), 3)); z -= dot(z, N[2])*N[2]
            N[3] = N[3] + b['It']*b['sf']*sp*np.sqrt(dt)*z
        t += dt; hit = N[0][:, 2] <= 0
        if hit.any():
            fr = (x[hit, 2]/(x[hit, 2] - N[0][hit, 2]))[:, None]; p = x[hit] + fr*(N[0][hit] - x[hit])
            out[live[hit]] = np.c_[p[:, :2], t - dt + fr[:, 0]*dt]
        k = ~hit; x, v, e, L = [a[k] for a in N]; live = live[k]
    if wind is not None: out[:, :2] += out[:, 2:]*np.array([wind[0], wind[1]])
    return out

def throws(b, n, rng, v=25., sv=3., el=14., sel=8., saz=6., k=.65, fs=7., spin_sign=-1, sbank=0., bank0=0., flutter=True):
    kap = 1 - k; r = lambda s: rng.normal(0, s, n) if s else np.zeros(n)
    V = v + r(sv); E = np.radians(el + r(sel)); A = np.radians(r(saz))
    disc = b['sg'] < 0
    P = E + np.radians((9 if disc else 0) + r(2 + (8 if disc else 10)*kap))
    W = r(.5 + 2*kap) if disc else r(.4 + 5*kap)
    S = 2*np.pi*(fs*(.5 + .5*k) if disc else 3*k)*spin_sign
    return V, E, A, fly(b, V, E, A, P, W, S, np.radians(bank0 + r(sbank)), rng if flutter else None)
def along(A, o): return o[:, 0]*np.cos(A) + o[:, 1]*np.sin(A), -o[:, 0]*np.sin(A) + o[:, 1]*np.cos(A)

def paired(el, n, seed=1, **kw):
    """Same speed and direction for both breads."""
    a = np.random.default_rng(seed); st = a.bit_generator.state
    V, E, A, o = throws(kw.pop('naan', NAAN), n, a, el=el, **kw); Rn, Yn = along(A, o)
    a2 = np.random.default_rng(seed); a2.bit_generator.state = st
    V2, E2, A2, o2 = throws(BAG, n, a2, el=el); assert np.allclose(V, V2) and np.allclose(E, E2)
    return Rn, Yn, along(A2, o2)[0]
