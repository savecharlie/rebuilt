"""Each bird's lead over its flock, by the recipe in the paper's supplement (S3 to S8), from the public flights.
Existing code looked at Dec 28 2026: spatsoc (R) has leader_direction_delay; this follows the paper's own steps instead.
  python3 delays.py FlockRoutes.mat BirdID.mat      writes delays.json
Data: Sasaki, Masuda, Mann, Biro 2022, doi.org/10.17632/6zjmy4wp3v.1 (positions in metres, 5 per second)."""
import sys, json, numpy as np, scipy.io as sio
DT, TMAX, KEEP = 0.2, 100, 1.5          # seconds per sample; search +-20 s; pairs beyond 1.5 s are dropped, as in the paper

def heading(p, step=1):
    d = p[step:] - p[:-step]; n = np.hypot(*d.T); n[n == 0] = np.nan
    return d / n[:, None]

def lag(a, b, fine=False):
    """tau > 0: a turns first. The lag that maximises <a(t).b(t+tau)>. fine=True interpolates between samples."""
    k = np.arange(-TMAX, TMAX + 1); n = len(a)
    c = np.array([np.nanmean((a[max(0, -s):n - max(0, s)] * b[max(0, s):n - max(0, -s)]).sum(1)) for s in k])
    i = int(np.argmax(c))
    if fine and 0 < i < len(c) - 1:
        y0, y1, y2 = c[i-1:i+2]; q = y0 - 2*y1 + y2
        return (k[i] + (0.5 * (y0 - y2) / q if q else 0)) * DT, c[i]
    return k[i] * DT, c[i]

def flock(tracks, fine=False, step=1):
    h = [heading(t[:, :2], step) for t in tracks]; N = len(h); T = np.full((N, N), np.nan)
    for i in range(N):
        for j in range(i):
            t, _ = lag(h[i], h[j], fine)
            if abs(t) <= KEEP: T[i, j], T[j, i] = t, -t
    return T

if __name__ == "__main__":
    R = sio.loadmat(sys.argv[1])["FlockRoutes"]; B = sio.loadmat(sys.argv[2])["BirdID_new"]; out = []
    for c in range(R.shape[1]):
        for r in range(R.shape[0]):
            if not R[r, c].size: continue
            tr = list(R[r, c].ravel()); T, F = flock(tr), flock(tr, True)
            out.append(dict(round=c, flock=r, birds=[int(b) for b in B[r, c].ravel()],
                            tau=np.where(np.isfinite(T), T, None).tolist(), fine=np.where(np.isfinite(F), F, None).tolist()))
    json.dump(out, open("delays.json", "w"))
    print(len(out), "flocks;", sum(len(o["birds"]) for o in out), "bird-flights")
