"""Has anybody ever been near enough by luck? Order of magnitude only.

Merger rate today 13 to 26 per cubic gigaparsec per year (GWTC-4.0 population paper), taken to have followed star
formation (Madau & Dickinson 2014). Stars at the density around the Sun, 0.1 per cubic parsec. Star clusters, where many of
these pairs may form, are far more crowded, and a pair's own third star is not luck: both would add to this.
"""
import numpy as np
from earshot import loudest
H0, Om = 67.7, 0.31
z = np.linspace(0, 12, 6000); E = np.sqrt(Om * (1 + z)**3 + 1 - Om)
yr = 9.78e11 / H0 / ((1 + z) * E); psi = (1 + z)**2.7 / (1 + ((1 + z) / 2.9)**5.6); psi /= psi[0]
span = np.sum((yr[1:] * psi[1:] + yr[:-1] * psi[:-1]) / 2 * np.diff(z))
D = 299792.458 / H0 * np.sum((1 / E[1:] + 1 / E[:-1]) / 2 * np.diff(z)) / 1e3; V = 4 / 3 * np.pi * D**3
r = loudest(20)[0]; per = 4 / 3 * np.pi * (r / 206265)**3 * 0.1
for R in (13, 26): print(f'rate {R}: {R * span * V:.1e} mergers inside {D:.1f} Gpc, ever; {R * span * V * per:.0f} stars within {r:.1f} au of one')
