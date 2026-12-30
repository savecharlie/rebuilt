"""Does the return map go to the outline's as epsilon shrinks?   python3 limit.py   (a few seconds)
Outline: E is the energy, z the other coordinate. dE'/dlogz -> -eps J, dlogz'/dE -> G'(E), where G(E) is the integral of g once
round the unperturbed loop of energy E. So the multipliers are 1 +- sqrt(-eps J G') to leading order: real if G' > 0, complex if G' < 0."""
import numpy as np, orbit as o
from concurrent.futures import ProcessPoolExecutor
a, eta = .1, .1
def job(q):
    ca, eps = q; c = ca/a**2; r = o.solve(a, eta, c, eps); p, vp, J = r['p'], r['vp'], r['J']; dV = np.expm1(vp); hv, hz = 1e-3, .03
    E = lambda s: (a*s)**2/2; m = lambda s: o.ready(a*s, eta, c)[2]          # at the loop the average is zero, so G' is T times the slope of the average
    G1 = r['tau']*eta*(m(1.002) - m(.998))/(E(1.002) - E(.998)); b = o.back
    P = np.c_[(b(vp + hv, 0, p)[1] - b(vp - hv, 0, p)[1])/(2*hv), (b(vp, hz, p)[1] - b(vp, -hz, p)[1])/(2*hz)]; e = np.linalg.eigvals(P)
    f = lambda x: f'{abs(x.imag):.3e}i' if abs(x.imag) > abs(x.real) else f'{abs(x.real):.3e}'
    return f'c a^2 {ca}, eps {eps:g}: first entry over -eps J {P[0,1]*dV/(-eps*J):+.3f}, second over G\' {P[1,0]/dV/G1:+.3f}; half the gap between the multipliers {f(complex(e[0]-e[1])/2)}, outline {f(np.sqrt(complex(-eps*J*G1)))}'
if __name__ == '__main__':
    with ProcessPoolExecutor(5) as x:
        for s in x.map(job, [(ca, e) for ca in (0, .8) for e in (2e-3, 5e-4, 1e-4, 2e-5, 5e-6)]): print(s, flush=True)
