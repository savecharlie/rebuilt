"""Both curves for every country with single-year fathers' rates in the Human Fertility Collection (Dudel & Kluesener).
The last row of each fathers' file is '59 and over', so it is the tail, never a hazard."""
import glob, numpy as np
from fathers import hazard, slope
def read(f):
    R={}
    for l in open(f,encoding='utf-8-sig'):
        v=[x.strip() for x in l.split(',')]
        if len(v)<12 or not v[4].isdigit() or v[4]!=v[5]: continue
        try: a,r=int(v[6]),float(v[10])
        except ValueError: continue
        if v[8]!='ACY' and v[8]!='ARDY': continue
        R.setdefault((v[8],v[14]),{}).setdefault(int(v[4]),{})[a]=r
    return max(R.values(),key=lambda d:len(d)) if R else {}
def curves(R,lo,top,start):
    """cohorts whose ages start..top are all observed; median hazard by age"""
    H={}; n=0
    for c in range(1900,2005):
        a0=next((a for a in range(lo,top+1) if all(c+x in R and x in R[c+x] for x in range(a,top+1))),None)
        if a0 is None or a0>start: continue
        n+=1; b=np.array([R[c+a][a] for a in range(a0,top+1)])
        with np.errstate(all='ignore'): h=hazard(b[:-1],b[-1])
        for a,x in zip(range(a0,top),h): H.setdefault(a,[]).append(x)
    A=np.array(sorted(H)); return n,A,np.array([np.median(H[a]) for a in A])
if __name__=='__main__':
    at=lambda A,h,a: h[A==a][0] if (A==a).any() else np.nan
    print('country   | fathers: n  h35   h40   h45   h50   h55 | 35-42  45-52  45-55 | mothers: n 25-35 35-43')
    al=[]
    for f in sorted(glob.glob('data/hfc/m_*.txt')):
        c=f[11:-4]; n,A,h=curves(read(f),15,59,45)
        if not n: print(f'{c:9s} | too short'); continue
        m,B,g=curves(read(f.replace('m_','f_')),15,50,35)
        r=[slope(A,h,35,42),slope(A,h,45,52),slope(A,h,45,55)]; q=[slope(B,g,25,35),slope(B,g,35,43)] if m else [np.nan]*2
        al.append(r+q); print(f'{c:9s} | {n:3d} '+' '.join(f'{at(A,h,a):.3f}' for a in(35,40,45,50,55))+' | '+' '.join(f'{x:+.3f}' for x in r)+f' | {m:3d} '+' '.join(f'{x:+.3f}' for x in q))
    print('median of countries',np.round(np.nanmedian(al,0),3))
