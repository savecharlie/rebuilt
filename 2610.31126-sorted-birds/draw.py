"""leaders.svg: birds ordered by their first flight, then the same birds in the same order on every later flight. Reads delays.json.
Plain SVG on purpose: matplotlib and plotly can draw the dots, but not one small file that follows light and dark mode and names a bird on hover."""
import json, numpy as np
from collections import defaultdict
v = defaultdict(list)
for o in json.load(open("delays.json")):
    T = np.array([[np.nan if x is None else x for x in r] for r in o["tau"]], float)
    if not (np.isfinite(T).sum(1) > 0).all(): continue
    t = np.nanmean(T, 1); t = t - t.mean()
    for b, x in zip(o["birds"], t): v[b].append(float(x))
B = sorted((b for b in v if len(v[b]) > 1), key=lambda b: -v[b][0]); n = len(B)
first = np.array([v[b][0] for b in B]); later = np.array([np.mean(v[b][1:]) for b in B])
print(n, "birds; first flight against the mean of the later ones, correlation %.2f" % np.corrcoef(first, later)[0, 1])
print("later flights: the ten who led most the first time average %+.3f s, the ten who led least %+.3f s" % (later[:10].mean(), later[-10:].mean()))
W, PW, L, T0, RH = 860, 350, 50, 84, 16; H = T0 + n * RH + 56; X = lambda p, s: L + p * (PW + 60) + PW / 2 + s * PW / 2
S = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" font-family="Georgia, serif" role="img" aria-label="Two panels. Left, {n} pigeons ordered by how far ahead they turned on their first flight. Right, the same order on later flights, where the slope is gone.">',
     '<style>.bg{fill:#fff}.t{fill:#191919}.s{fill:#666}.g{stroke:#ddd}.z{stroke:#888}.d{fill:#257de0;stroke:#fff}.o{fill:#257de0;opacity:.28}@media(prefers-color-scheme:dark){.bg{fill:#191919}.t{fill:#efefef}.s{fill:#9c9c9c}.g{stroke:#383838}.z{stroke:#808080}.d{fill:#338ced;stroke:#191919}.o{fill:#338ced;opacity:.4}}</style>',
     f'<rect class="bg" width="{W}" height="{H}"/>']
for p, title in enumerate(("First flight, sorted", "Same birds, same order, later flights")):
    S.append(f'<text class="t" x="{X(p,0):.0f}" y="28" font-size="18" text-anchor="middle">{title}</text>')
    S.append(f'<text class="s" x="{X(p,-1):.0f}" y="56" font-size="13">turns after the others</text><text class="s" x="{X(p,1):.0f}" y="56" font-size="13" text-anchor="end">turns first</text>')
    for s in (-1, -.5, 0, .5, 1):
        S.append(f'<line class="{"g" if s else "z"}" x1="{X(p,s):.1f}" x2="{X(p,s):.1f}" y1="{T0-14}" y2="{T0+n*RH}"/><text class="s" x="{X(p,s):.1f}" y="{T0+n*RH+18}" font-size="12" text-anchor="middle">{f"{s:+.1f} s" if s else "0"}</text>')
for k, b in enumerate(B):
    y = T0 + k * RH
    S.append(f'<circle class="d" cx="{X(0,first[k]):.1f}" cy="{y}" r="5.5" stroke-width="2"><title>Bird {b}: {first[k]:+.2f} s</title></circle>')
    for x in v[b][1:]: S.append(f'<circle class="o" cx="{X(1,x):.1f}" cy="{y}" r="3.5"/>')
    S.append(f'<circle class="d" cx="{X(1,later[k]):.1f}" cy="{y}" r="5.5" stroke-width="2"><title>Bird {b}, average of {len(v[b])-1} later flights: {later[k]:+.2f} s</title></circle>')
S.append(f'<text class="s" x="{X(1,0):.0f}" y="{T0+n*RH+42}" font-size="13" text-anchor="middle">pale dots are single flights, dark dots their average</text></svg>')
open("leaders.svg", "w").write("\n".join(S))
