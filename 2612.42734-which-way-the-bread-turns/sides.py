"""Which side of the line does it land on? For each candidate moment, over speeds and spins nobody has to measure.
python3 sides.py ELEVATION NAAN(ref|thrown) BANKSCATTER ATTACK   -> share of throws landing on the 'turn' side: the side a
nose-down moment sends it, left for anticlockwise spin, right for clockwise."""
import sys, numpy as np, bread as B
el, which, sb, att = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
base = B.NAAN if which == 'ref' else B.THROWN; n = 500
print(f'elevation {el:g}, {which} naan, bank scatter {sb:g} deg, nose {att:g} deg above the path. share on the turn side, and median metres that way')
VS, FS = (12, 18, 25, 32), (4, 7, 12)
print('moment     ' + ''.join(f'{v:4d}m/s{f:3d}rev  ' for v in VS for f in FS))
for nm, (c0, ca) in B.MOMENTS.items():
    row = []
    for v in VS:
        for f in FS:
            rng = np.random.default_rng(7); b = dict(base, cm0=c0, cm=ca/2)
            V = v + rng.normal(0, .12*v, n); E = np.radians(el + rng.normal(0, 5, n)); A = np.radians(rng.normal(0, 6, n))
            P = E + np.radians(att + rng.normal(0, 4.8, n)); o = B.fly(b, V, E, A, P, rng.normal(0, 1.2, n), 2*np.pi*f, np.radians(rng.normal(0, sb, n)), rng)
            y = o[:, 1]                       # measured from where the thrower was aiming, not from where it left the hand
            row.append(f'{100*(y > 0).mean():4.0f}% {np.median(y):+6.1f}  ')
    print(f'{nm:10s} ' + ' '.join(row))
