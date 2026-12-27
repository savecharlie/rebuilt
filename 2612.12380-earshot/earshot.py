"""How near would you have to be to hear two black holes merge, in a vacuum, through your own skull?

A rebuild from the text of A. J. Steinmetz, arXiv:2612.12380 (Dec 23 2026), with his published input table
(CC BY 4.0, doi:10.5281/zenodo.24958498). His scripts were not run or copied; only the numbers in the table are his.

    python3 earshot.py        the audible distances, against the ones the note quotes
"""
import numpy as np
G, c, MSUN, AU, MPC, LSUN = 6.674e-11, 2.998e8, 1.989e30, 1.496e11, 3.086e22, 3.828e26
TSUN = G * MSUN / c**3
R_EAR, FS, T0 = 0.049, 1000.0, 0.3

F_HZ = [125, 250, 315, 400, 500, 630, 750, 800, 1000, 1250, 1500, 1600, 2000, 2500, 3000, 3150, 4000, 5000, 6000, 6300, 8000]
F_DB = [82.5, 67, 64, 61, 58, 52.5, 48.5, 47, 42.5, 39, 36.5, 35.5, 31, 29.5, 30, 31, 35.5, 40, 40, 40, 40]   # re 1 uN
A_HZ = [100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600, 2000, 2500, 3150, 4000, 5000, 6300, 8000, 10000]
A_DB = {'skin_1D': [-4.1, -3.3, -2.5, -2.3, -3.8, -9.9, -16.6, -16.3, -10.7, -2.0, 3.9, 4.7, 4.5, 6.8, 11.3, 12.8, 8.3, 12.2, 12.2, 9.4, -2.6],
        'implant_1D': [-10.4, -8.7, -7.4, -7.5, -7.3, -6.5, -6.4, -6.3, -6.4, -3.8, 1.2, 5.3, 8.2, 10.3, 15.0, 16.7, 16.9, 18.5, 21.0, 20.7, 18.9],
        'implant_3D': [-0.2, 0.4, -2.1, -2.2, -3.0, -1.4, 0.6, 1.6, 3.1, 7.0, 11.7, 14.0, 15.7, 17.5, 20.1, 21.6, 22.9, 25.3, 27.4, 25.9, 21.5]}


def kappa(f): return 1 / (1 + (f / FS)**2)


# on the skin, one axis; and the same moved to three axes by the implant's difference; their geometric mean.
# (The three-axis step is in his script's docstring and not in the note. Without it I got 0.81 au for GW170817.)
ACC = np.array(A_DB['skin_1D']) + (np.array(A_DB['implant_3D']) - np.array(A_DB['implant_1D'])) / 2


def a_threshold(f):
    """rms acceleration of the inner ear at the threshold of hearing, m/s^2, smoothed over an octave"""
    lf = np.log2(np.geomspace(10, 16000, 1200)); x = 2**lf
    F = np.interp(lf, np.log2(F_HZ), F_DB)
    F = np.where(x < 125, 82.5 + (82.5 - 67.0) * np.log2(125 / x), F)            # below the data: carry the slope on
    A = np.interp(lf, np.log2(A_HZ), ACC)
    d = F - 120 + A; s = 1 / 2.3548; w = np.exp(-0.5 * ((lf[:, None] - lf[None, :]) / s)**2)
    d = (w @ d) / w.sum(1)
    return 10**(np.interp(np.log2(f), lf, d) / 20)


def h_threshold(f): return 2 * np.sqrt(2) * a_threshold(f) / ((2 * np.pi * f)**2 * R_EAR * kappa(f))


PA = dict(merg=(2.9740e-1, 4.4810e-2, 9.5560e-2), ring=(5.9411e-1, 8.9794e-2, 1.9111e-1),
          sig=(5.0801e-1, 7.7515e-2, 2.2369e-2), cut=(8.4845e-1, 1.2848e-1, 2.7299e-1))


def corners(M, eta=0.25): return {k: (a * eta**2 + b * eta + d) / (np.pi * M * TSUN) for k, (a, b, d) in PA.items()}


def f_contact(M, R=12e3): return np.sqrt(G * M * MSUN / (2 * R)**3) / np.pi


def amplitude(f, M, r_au, stars=False, eta=0.25, sharp=True):
    """|h(f)| of an equal-mass merger seen face-on, Eq. (1); sharp=False leaves the end open"""
    q = corners(M, eta); r = r_au * AU
    C = np.sqrt(5 * eta / 24) * np.pi**(-2 / 3) * (c / r) * (M * TSUN)**(5 / 6) * q['merg']**(-7 / 6)
    x = f / q['merg']; w = np.pi * q['sig'] / 2 * (q['ring'] / q['merg'])**(-2 / 3)
    L = q['sig'] / (2 * np.pi) / ((f - q['ring'])**2 + q['sig']**2 / 4)
    h = np.where(f < q['merg'], x**(-7 / 6), np.where(f < q['ring'], x**(-2 / 3), w * L))
    end = min(q['cut'], f_contact(M)) if stars else q['cut']
    return np.where(f < end, C * h, 0.0) if sharp else C * h


def sweep_rate(f, M, eta=0.25):
    Mc = eta**0.6 * M * TSUN
    return 96 / 5 * np.pi**(8 / 3) * Mc**(5 / 3) * f**(11 / 3)


FI = np.geomspace(20, 12500, 2600); ERB = 24.7 * (4.37 * FI / 1000 + 1)


def loudest(M, stars=False):
    """max over the ear's filters of (strain delivered at 1 au) / (strain needed) = the audible distance in au"""
    fine = np.geomspace(5, 14000, 40000); h2 = amplitude(fine, M, 1.0, stars)**2
    I = np.concatenate([[0], np.cumsum((h2[1:] + h2[:-1]) / 2 * np.diff(fine))])
    E = 2 * (np.interp(FI + ERB / 2, fine, I) - np.interp(np.maximum(FI - ERB / 2, 5), fine, I))
    q = corners(M); T = np.where(FI < q['merg'], np.maximum(ERB / sweep_rate(FI, M), 1 / ERB), 1 / ERB)
    h = np.sqrt(2 * E / T) * np.minimum(1, T / T0)**(1 / 3)
    R = h / h_threshold(FI); i = R.argmax()
    return R[i], FI[i], R


def flux(M, r_au, h, f):
    """W/m^2 carried by a circularly polarised wave of strain h at frequency f"""
    return c**3 / (16 * np.pi * G) * 2 * (2 * np.pi * f * h)**2


PEAK_W = 3.6e49        # W, GW150914 at its loudest (Abbott et al. 2016, PRL 116, 061102)

if __name__ == '__main__':
    f = np.array([125, 250, 400, 1000, 2000, 4000])
    print('threshold, 1e-4 m/s^2:', dict(zip(f.tolist(), np.round(a_threshold(f) * 1e4, 1).tolist())), '(note: about 2 from 400 to 4000 Hz)')
    m = np.geomspace(5, 45, 40); g = [loudest(x)[0] for x in m]
    rows = [('GW150914, 65 Msun', loudest(65)[0], '0.7'), ('GW170817, 2.74 Msun, stars', loudest(2.74, True)[0], '0.9'),
            ('holes of 2.74 Msun', loudest(2.74)[0], '1.1'), ('5 to 45 Msun, least', min(g), '2'), ('5 to 45 Msun, most', max(g), '4'),
            ('2 Msun', loudest(2)[0], '> 0.5'), ('70 Msun', loudest(70)[0], '> 0.5'), ('120 Msun', loudest(120)[0], '0.1')]
    for n, a, b in rows: print(f'{n:30s} {a:6.2f} au   note: {b}')
    r = loudest(65)[0]; F = PEAK_W / (4 * np.pi * (r * AU)**2)
    print(f'at {r:.2f} au: {F:.2e} W per square metre at the peak = {F / LSUN:.2f} Suns')
