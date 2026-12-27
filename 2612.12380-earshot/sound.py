"""The merger as the inner ear would get it, turned into something headphones can play.

The strain h(t) is the whole waveform of Ajith et al. 2008 (PhenomA; amplitude Table I, phase Table II, read from
the paper's source). The ear feels its second derivative. Each pitch is then divided by the bone threshold and
multiplied by the ordinary threshold for sound in air (Terhardt 1979), so a pitch that would be 30 dB above
hearing in your skull comes out of the headphones 30 dB above hearing.

    python3 sound.py          writes clips/*.wav, and checks each against the inspiral formula
"""
import json, os, wave
import numpy as np
import earshot as e
FS = 16000
PSI = {0: (1.7516e-1, 7.9483e-2, -7.2390e-2), 2: (-5.1571e1, -1.7595e1, 1.3253e1), 3: (6.5866e2, 1.7803e2, -1.5972e2),
       4: (-3.9031e3, -7.7493e2, 8.8195e2), 6: (-2.4874e4, -1.4892e3, 4.4588e3), 7: (2.5196e4, 3.3970e2, -3.9573e3)}
FULL_SCALE = 94.0      # dB SPL that a full-scale sine stands for: loud headphones


def phase(f, M, eta=0.25):
    v = np.pi * M * e.TSUN * f
    return sum((x * eta**2 + y * eta + z) / eta * v**((k - 5) / 3) for k, (x, y, z) in PSI.items())


def air_threshold(f):
    """dB SPL"""
    k = f / 1000; return 3.64 * k**-0.8 - 6.5 * np.exp(-0.6 * (k - 3.3)**2) + 1e-3 * k**4


def clip(M, stars, seconds, tail=0.25):
    """(strain, pressure in Pa) at 1 au; the loudest moment is `tail` seconds before the end"""
    n = int(2**np.ceil(np.log2((seconds + 6) * FS))); f = np.fft.rfftfreq(n, 1 / FS); ok = f > 4
    x = f[ok]; q = e.corners(M)
    end = e.f_contact(M) if stars else q['cut']    # the note stops dead there; a dead stop in pitch rings for ever in time
    A = e.amplitude(x, M, 1.0, sharp=False) / (1 + np.exp(np.minimum((x - end) / (0.04 * end), 500)))
    low = (5 / 256 / (seconds + 2))**(3 / 8) * (0.25**0.6 * M * e.TSUN)**(-5 / 8) / np.pi       # earlier notes would wrap round into the clip
    A = A * np.clip((x - 0.9 * low) / (0.1 * low), 0, 1)
    if stars: ph = -3 / 128 * (np.pi * 0.25**0.6 * M * e.TSUN * x)**(-5 / 3)     # the table was fitted to heavy pairs: an octave off here
    else:
        d = 0.01 * q['merg']; ph = phase(x, M) - (phase(q['merg'] + d, M) - phase(q['merg'] - d, M)) / (2 * d) * x     # merger at t = 0
    H = np.zeros(n // 2 + 1, complex); H[ok] = A * np.exp(1j * ph)                   # this sign: low notes first
    E = np.zeros(n // 2 + 1)
    E[ok] = 0.5 * (2 * np.pi * x)**2 * e.R_EAR * e.kappa(x) / e.a_threshold(x) * 2e-5 * 10**(air_threshold(np.maximum(x, 20)) / 20)
    out = []
    for S in (H, H * E):
        y = np.fft.irfft(S, n) * FS; y = np.roll(y, int(seconds * FS)); out.append(y[:int((seconds + tail) * FS)])
    return out


def pitch(y, at):
    """instantaneous frequency around a time, from zero crossings"""
    i = int(at * FS); w = y[i - 1200:i + 1200]; z = np.where((w[:-1] < 0) & (w[1:] >= 0))[0]
    z = z + w[z] / (w[z] - w[z + 1]); return FS / np.diff(z).mean()


CLIPS = [('stars', 2.74, True, 9.0), ('twenty', 20, False, 2.0), ('gw150914', 65, False, 1.2), ('heavy', 200, False, 1.2)]

if __name__ == '__main__':
    os.makedirs('clips', exist_ok=True); meta = {}
    for name, M, stars, sec in CLIPS:
        h, p = clip(M, stars, sec); Mc = 0.25**0.6 * M * e.TSUN
        for tau in ([4.0, 1.0] if stars else [0.5, 0.2] if M < 100 else [0.2]):
            want = (5 / 256 / tau)**(3 / 8) * Mc**(-5 / 8) / np.pi
            print(f'{name:9s} {tau:5.2f} s before: {pitch(h, sec - tau):7.1f} Hz, leading order {want:7.1f}')
        pk = np.abs(p).max(); R, fbest, prof = e.loudest(M, stars)
        spl = 20 * np.log10(pk / np.sqrt(2) / 2e-5)
        heard = [x for x in e.FI[prof > 1e-4]]
        print(f'{name:9s} audible to {R:.2f} au, best near {fbest:.0f} Hz; peak at 0.0001 au {spl + 80:.0f} dB SPL; heard there from {min(heard):.0f} Hz')
        fade = np.minimum(1, np.arange(len(p)) / (0.05 * FS)); y = p / pk * fade
        end = int(0.02 * FS); y[-end:] *= np.linspace(1, 0, end)
        with wave.open(f'clips/{name}.wav', 'wb') as w:
            w.setnchannels(1); w.setsampwidth(2); w.setframerate(FS); w.writeframes((y * 32000).astype('<i2').tobytes())
        # gain that turns the unit-peak clip into the right level at 1 au, with FULL_SCALE at digital full scale
        meta[name] = dict(M=M, stars=stars, seconds=sec, dur=len(y) / FS, reach_au=round(float(R), 3), gain_1au=float(pk / (np.sqrt(2) * 2e-5 * 10**(FULL_SCALE / 20))),
                          f0=float((5 / 256 / sec)**(3 / 8) * Mc**(-5 / 8) / np.pi), peak_W=3.6e49 if not stars else 6.4 / 16 * (e.G * M * e.MSUN / e.c**2 / 24e3)**5 * e.c**5 / e.G, fend=float(e.f_contact(M) if stars else e.corners(M)['ring']))
        print('   ', meta[name])
    json.dump(meta, open('clips/meta.json', 'w'), indent=1)
