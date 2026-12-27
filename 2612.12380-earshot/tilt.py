"""Where to point your head. The note takes the ears' line square to the wave. What if it isn't?

A wave going along k moves a free thing at x by (1/2) h'' . x, and h . k = 0: nothing along its own direction moves.
So an inner ear that lies along k from the head's balance point feels nothing. The two inner ears are not on one line
through that point: they sit 78 mm apart in men, 74 in women (Avci 2015, CT of 60 adults), and the balance point is
about 30 mm above the ear canals (Higgins et al. 2023), which is what 49 mm from it to each inner ear needs.
Face-on pair, so the wave is circular and only the angle to k matters: size = sin(angle).

The head is taken as rigid and free, as in the note. No neck, and no turning by the wave.
"""
import numpy as np
from earshot import R_EAR
OUT = 0.076 / 2; DOWN = np.sqrt(R_EAR**2 - OUT**2)
EAR = {'left': np.array([-OUT, 0, -DOWN]) / R_EAR, 'right': np.array([OUT, 0, -DOWN]) / R_EAR}   # x right, y ahead, z up


def lean(v, deg):
    """lean the head toward its left shoulder"""
    a = np.radians(deg); x, y, z = v; return np.array([x * np.cos(a) - z * np.sin(a), y, x * np.sin(a) + z * np.cos(a)])


def heard(v, k): return np.linalg.norm(np.cross(v, k))


if __name__ == '__main__':
    print(f'each inner ear: {OUT * 1000:.0f} mm out, {DOWN * 1000:.0f} mm below the balance point')
    ang = np.degrees(np.arctan2(DOWN, OUT)); left = np.array([-1.0, 0, 0])
    for name, k, a in (('facing it', np.array([0, 1.0, 0]), 0), ('it is on your left, head upright', left, 0),
                       (f'leaning {ang:.0f} deg toward it', left, ang), (f'leaning {ang:.0f} deg away', left, -ang), ('it is overhead', np.array([0, 0, 1.0]), 0)):
        s = {n: heard(lean(v, a), k) for n, v in EAR.items()}
        print(f'{name:34s}', '  '.join(f'{n} {x:.2f} ({20 * np.log10(max(x, 1e-9)):.1f} dB)' if x > 1e-6 else f'{n} nothing' for n, x in s.items()))
    # can both be made quiet at once? every direction, by brute force
    t, p = np.meshgrid(np.linspace(0, np.pi, 721), np.linspace(0, 2 * np.pi, 1441)); K = np.stack([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)], -1)
    S = [np.linalg.norm(np.cross(v, K), axis=-1) for v in EAR.values()]; w = np.maximum(*S); i = np.unravel_index(w.argmin(), w.shape)
    print(f'the quietest the louder ear can get: {w[i]:.2f}, wave along {np.round(K[i], 2)}')
    for d in (5, 10): print(f'{d} deg off the silent line: {20 * np.log10(np.sin(np.radians(d))):.0f} dB')
