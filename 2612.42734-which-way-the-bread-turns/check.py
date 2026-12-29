"""His numbers and mine, in five parts that don't depend on each other: python3 check.py one|38|14|moments38|moments14. About 15 s each."""
import sys, numpy as np, bread as B
part = sys.argv[1]
if part == 'one':
    r = B.fly(B.NAAN, np.array([25.]), np.radians(14), 0, np.radians(23), 0, 2*np.pi*7*.825*np.array([1.]))[0]
    print(f"one flat throw, no scatter   his 36.24 m, 5.5 aside    mine {r[0]:.4f}, {abs(r[1]):.2f}   (to the {'left' if r[1]>0 else 'right'} for anticlockwise)")
    h = B.fly(B.NAAN, np.array([25.]), np.radians(14), 0, np.radians(23), 0, 2*np.pi*7*.825, dt=.0015)[0]
    print(f"  at a quarter of the step   his 36.2398              mine {h[0]:.4f}")

MED = {38: (29.20, 26.60, 57.1, 6.07), 14: (33.99, 23.05, 95.2, 5.63)}
if part in ('38', '14'):
    el = int(part); hn, hb, hp, hy = MED[el]; n, y, b = B.paired(el, 20000)
    print(f"{el} deg  his: naan {hn} bag {hb} naan wins {hp}% aside {hy}   mine: {np.median(n):.2f} {np.median(b):.2f} {100*(n>b).mean():.1f}% {np.median(abs(y)):.2f}")
if part.startswith('moments'):
    el = int(part[7:])
    for nm, h in [('Hummel', {38: (29.1, 58.6), 14: (28.1, 77.9)}), ('Stilley', {38: (32.8, 73.3), 14: (32.8, 94.8)}), ('positive', {38: (12.3, 2.8), 14: (30.1, 73.5)})]:
        c0, ca = B.MOMENTS[nm]; a = B.paired(el, 4000, naan=dict(B.NAAN, cm0=c0, cm=ca/2))
        print(f"{el} deg {nm:9s} his {h[el][0]} {h[el][1]}%   mine {np.median(a[0]):.1f} {100*(a[0]>a[2]).mean():.1f}%")
