"""Which fathers' files really have an open end? If births go on past 59, the '59 and over' row must hold more than the
row for 58 alone. That rule looks only at the last two rows, never at the slope."""
import glob, numpy as np
from countries import read,curves
from fathers import slope
keep=[]
for f in sorted(glob.glob('data/hfc/m_*.txt')):
    c=f[11:-4]; R=read(f); q=np.median([R[y][59]/R[y][58] if R[y][58]>0 else 0 for y in R]); n,A,h=curves(R,15,59,45)
    if not n: continue
    o=q>1; k=(A>=42)&(A<=55); print(f"{c:9s} 59+/58 = {q:5.2f} {'open' if o else 'CUT '}  cohorts {n:2d}  45-55 slope {slope(A,h,45,55):+.3f}  level 42-55: {np.nanmean(h[k]):.3f}")
    if o: keep.append((slope(A,h,45,55),np.nanmean(h[k]),c))
print('open files:',len(keep),' slope median %.3f (%.3f to %.3f)'%(np.median([k[0] for k in keep]),min(keep)[0],max(keep)[0]),' level median %.3f (%.3f to %.3f)'%(np.median([k[1] for k in keep]),min(k[1] for k in keep),max(k[1] for k in keep)))
