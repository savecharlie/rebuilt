"""Three delay-coupled Stuart-Landau oscillators, eqs (8)-(10) of arXiv:2511.08014v2 (noise off).
L,R are the base flames, C the vertex. t1 = base delay (L-R), t2 = waist delay (L-C, R-C).
RK4, fixed step, delays rounded to the step; half-step history by 4-point interpolation."""
import numpy as np
L, C, R = 0, 1, 2

def simulate(K, t1, t2, T=200., dt=0.01, w=10., a=1., z0=None, seed=0, keep=20., K2=None):
    """Vectorised over parameter arrays. K2 = vertex-base strength (default: same as K).
    Returns Z[time, case, 3] over the last `keep` time units."""
    K, t1, t2 = np.broadcast_arrays(*map(np.atleast_1d, (K, t1, t2)))
    n = K.size; K1 = K.astype(float); K2 = K1 if K2 is None else np.broadcast_to(np.atleast_1d(K2), (n,)).astype(float)
    d1 = np.rint(t1/dt).astype(int); d2 = np.rint(t2/dt).astype(int)
    M = int(max(d1.max(), d2.max())) + 4; N = int(round(T/dt)); kp = int(round(keep/dt))
    rng = np.random.default_rng(seed)
    if z0 is None: z0 = 0.1*(rng.normal(size=(n, 3)) + 1j*rng.normal(size=(n, 3)))
    H = np.zeros((M, n, 3), complex); H[:] = z0          # constant history
    z = np.array(z0, complex); idx = np.arange(n); out = []
    lin = a + 1j*w
    def lag(m, d, half):
        if not half: return H[(m-d) % M, idx]
        # value at (m-d)+1/2 ; for d<2 fall back to points that already exist
        p = [H[(m-d+k) % M, idx] for k in (-1, 0, 1, 2)]
        c = (-p[0] + 9*p[1] + 9*p[2] - p[3])/16
        b = (3*p[2] + 6*p[1] - p[0])/8
        return np.where((d >= 2)[:, None], c, b)
    k1 = K1[:, None]; k2 = K2[:, None]
    def f(z, A, B):                                       # A: lagged t1, B: lagged t2
        g = (lin - np.abs(z)**2)*z
        g[:, L] += K2*(B[:, C]-z[:, L]) + K1*(A[:, R]-z[:, L])
        g[:, C] += K2*(B[:, L]-z[:, C]) + K2*(B[:, R]-z[:, C])
        g[:, R] += K1*(A[:, L]-z[:, R]) + K2*(B[:, C]-z[:, R])
        return g
    for m in range(N):
        H[m % M] = z
        A0, B0 = lag(m, d1, 0), lag(m, d2, 0); Ah, Bh = lag(m, d1, 1), lag(m, d2, 1); A1, B1 = lag(m+1, d1, 0), lag(m+1, d2, 0)
        q1 = f(z, A0, B0); q2 = f(z+dt/2*q1, Ah, Bh); q3 = f(z+dt/2*q2, Ah, Bh); q4 = f(z+dt*q3, A1, B1)
        z = z + dt/6*(q1+2*q2+2*q3+q4)
        if m >= N-kp: out.append(z.copy())
    return np.array(out)

def describe(Z):
    """amplitude (rms) of each flame, mean relative phase and its spread (0 = locked), per case"""
    amp = np.sqrt((np.abs(Z)**2).mean(0))
    def rel(i, j):
        u = Z[..., i]*np.conj(Z[..., j]); u = u/np.maximum(np.abs(u), 1e-300); m = u.mean(0)
        return np.degrees(np.angle(m)), 1-np.abs(m)
    return amp, rel(L, R), rel(L, C), rel(C, R)
