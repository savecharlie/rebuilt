"""Nothing measured but where it landed. Speed 16-34 m/s, spin 3-14 rev/s, elevation 10+-5, nose 2-16 deg above the path,
all drawn blind; keep the throws that went 40 m or more, as his did. python3 unknown.py MODE
  moments   the five moments, with tilt scatter 10 deg and a steady tilt of -15, 0, +15 deg (a thrower's habit)
  pairs     the same habit, but throws alternate between the two spins, and the side is judged by the difference
  balance   what the side really measures: the angle at which the moment is zero, against its slope
  wind      a steady wind blowing across, and whether five throws with each spin still get round it"""
import sys, numpy as np, bread as B
def blind(c0, ca, n, seed, habit=0., spin=1, wind=0.):
    r = np.random.default_rng(seed); b = dict(B.THROWN, cm0=c0, cm=ca/2)
    V = r.uniform(16, 34, n); E = np.radians(r.normal(10, 5, n)); A = np.radians(r.normal(0, 6, n))
    P = E + np.radians(r.uniform(2, 16, n)); S = 2*np.pi*r.uniform(3, 14, n)*spin
    o = B.fly(b, V, E, A, P, r.normal(0, 1.2, n), S, np.radians(habit + r.normal(0, 10, n)), r, wind=(0., wind) if wind else None)
    d = np.hypot(o[:, 0], o[:, 1]); k = (d >= 40) & (o[:, 0] > 0)
    return o[k, 1], k.mean()
mode = sys.argv[1]
if mode == 'moments':
    print('throws of 40 m or more. tilt habit: + leans the lift to the turn side\nmoment      habit  reach 40 m  on turn side  median aside (m)   5% to 95%')
    for nm, (c0, ca) in B.MOMENTS.items():
        for h in (-15, 0, 15):
            y, f = blind(c0, ca, 2500, 3, h)
            print(f'{nm:10s} {h:+4d}   {100*f:5.0f}%      {100*(y>0).mean():5.0f}%        {np.median(y):+6.1f}        {np.percentile(y,5):+.0f} to {np.percentile(y,95):+.0f}')
if mode == 'pairs':
    print('the habit stays put in space while the spin is reversed: median landing anticlockwise minus clockwise, halved (m)')
    for nm, (c0, ca) in B.MOMENTS.items():
        row = []
        for h in (-15, 0, 15):
            a, _ = blind(c0, ca, 1500, 3, h, 1); c, _ = blind(c0, ca, 1500, 4, h, -1); row.append((np.median(a) - np.median(c))/2)
            rr = np.random.default_rng(1); T = [np.median(rr.choice(a, 5)) - np.median(rr.choice(c, 5)) > 0 for _ in range(4000)]; row.append(100*np.mean(T))
        print(f'{nm:10s} ' + '  '.join(f'habit {h:+d}: {row[2*i]:+6.1f}, five each says turn {row[2*i+1]:3.0f}%' for i, h in enumerate((-15, 0, 15))))
if mode == 'balance':
    print('median metres to the turn side, throws of 40 m or more. rows: slope per radian; columns: angle where the moment is zero\n        ' + ''.join(f'{z:8d}' for z in (-4, 0, 2, 4, 6, 9, 12)))
    for ca in (.06, .13, .25, .43):
        print(f'{ca:5.2f}   ' + ''.join(f'{np.median(blind(-ca*np.radians(z), ca, 700, 5)[0]):+8.1f}' for z in (-4, 0, 2, 4, 6, 9, 12)), flush=True)
if mode == 'wind':
    print('a steady wind from one side, + blows towards the turn side of an anticlockwise throw. share landing on the turn side, median metres; then five each')
    for nm, (c0, ca) in B.MOMENTS.items():
        row = []
        for w in (0, 2, -2, 4, -4):
            a, _ = blind(c0, ca, 900, 3, 0, 1, w); row.append(f'{w:+d} m/s: {100*(a>0).mean():3.0f}% {np.median(a):+6.1f}')
        for w in (2, 4):
            a, _ = blind(c0, ca, 900, 3, 0, 1, w); c, _ = blind(c0, ca, 900, 4, 0, -1, w); rr = np.random.default_rng(1)
            row.append(f'five each in {w}: turn {100*np.mean([np.median(rr.choice(a, 5)) - np.median(rr.choice(c, 5)) > 0 for _ in range(3000)]):3.0f}%')
        print(f'{nm:10s} ' + '  '.join(row), flush=True)
