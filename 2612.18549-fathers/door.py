"""Is a closing door enough? Take real fathers, throw away every birth after age T, and see whether their curve now climbs
like the mothers' does. Straightness is the size of the wiggle left over after the best straight line, ages 22 to 42.
Builds on fathers.py and countries.py."""
import glob, warnings, numpy as np
from fathers import hazard, gm
from countries import read
warnings.filterwarnings('ignore')
def fit(R,top,a=22,b=42):
    out=[]
    for c in range(1900,2005):
        ages=range(a,top+1)
        if not all(c+x in R and x in R[c+x] for x in ages): continue
        h=hazard(np.array([R[c+x][x] for x in ages]),0)[:b-a+1]
        if not np.all(np.isfinite(h)&(h>0)): continue
        p=np.polyfit(np.arange(a,b+1),np.log(h),1); out.append((p[0],np.std(np.log(h)-np.polyval(p,np.arange(a,b+1)))))
    return np.array(out)
if __name__=='__main__':
    FIN={y+1990:{a+15:gm[y,a] for a in range(40)} for y in range(36)}
    print('country    mothers: n slope wiggle | fathers with a door at 45      46      47      49 (slope, wiggle)'); T={}
    for f in sorted(glob.glob('data/hfc/m_*.txt')):
        c=f[11:-4]; F=read(f); W=FIN if c=='FIN' else read(f.replace('m_','f_'))
        m=fit(W,49); fs=[fit(F,t) for t in(45,46,47,49)]
        if not len(m) or not len(fs[0]): continue
        T[c]=[np.median(m,0)]+[np.median(x,0) if len(x) else np.array([np.nan]*2) for x in fs]
        print(f'{c:9s} {len(m):3d} {T[c][0][0]:.3f} {T[c][0][1]:.3f} | '+f'{len(fs[0]):3d}  '+'  '.join(f'{x[0]:.3f} {x[1]:.3f}' for x in T[c][1:]))
    A=np.array(list(T.values())); print('median       ',' '.join(f'{x[0]:.3f} {x[1]:.3f} |' for x in np.nanmedian(A,0)))
    for i,t in enumerate((45,46,47,49),1): print(f'door at {t}: fathers straighter than mothers in {int(np.nansum(A[:,i,1]<A[:,0,1]))} of {int(np.isfinite(A[:,i,1]).sum())} countries')
