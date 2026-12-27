"""Try to break the flat part. Finland's own tables. Builds on fathers.py; the hazard is equation 4 of the paper, which is
also what the authors' R code computes (github.com/jssalvrz/Born-Once-Die-Once)."""
import numpy as np
from fathers import *
F3,_=load('14mp.json'); F3=F3[...,0,0]
cs=range(1950,1967); s=slope
def med(g,cs,lo,hi,tailmul=1,sex=None):
    H={}
    for c in cs:
        r=cohort(g,c,lo,hi,sex)
        if r is None: continue
        for a,x in zip(r[0],hazard(r[1],r[2]*tailmul)): H.setdefault(int(a),[]).append(x)
    A=np.array(sorted(H)); return A,np.array([np.median(H[a]) for a in A])
print('1. known answers')
x=np.arange(15,60)
for nm,true in(('Gompertz 0.10',.02*np.exp(.10*(x-20))),('flat 0.23 after 42',np.where(x<42,.23*np.exp(-.02*(42-x)),.23))):
    S=np.exp(-np.r_[0,np.cumsum(true)]); b=S[:-1]-S[1:]; h=hazard(b,S[-1]); print('  ',nm,'35-45 %.3f  45-55 %.3f'%(s(x,h,35,45),s(x,h,45,55)))
print('2. what I assume about fathers of 60 and over')
for t in(0,.5,1,2,3): A,h=med(gf,cs,15,59,t); print(f'   x{t}: 45-55 {s(A,h,45,55):+.3f}  45-59 {s(A,h,45,59):+.3f}   h45 {h[A==45][0]:.3f} h55 {h[A==55][0]:.3f}')
print('3. by which child it is for him')
for o in('1','2','3','4'):
    g=grid(F3,fl[2],order=o,orders=fl[1]); A,h=med(g,cs,15,59); print(f'   child {o}: 35-42 {s(A,h,35,42):+.3f}  45-55 {s(A,h,45,55):+.3f}   h at 35,40..55:',np.round([h[A==a][0] for a in(35,40,45,50,55)],3))
print('   mothers by birth order')
for o in('1','2','3','4'):
    g=grid(M,ml[1],lo=15,hi=54,order=o,orders=ml[3]); A,h=med(g,range(1955,1972),15,54); print(f'   child {o}: 25-35 {s(A,h,25,35):+.3f} 35-42 {s(A,h,35,42):+.3f}')
print('4. early and late cohorts')
for r in((1950,1955),(1956,1960),(1961,1966)): A,h=med(gf,range(r[0],r[1]+1),15,59); print('  ',r,f'45-55 {s(A,h,45,55):+.3f}',np.round([h[A==a][0] for a in(42,45,50,55) if (A==a).any()],3))
print('5. pretend fathers stop at 45, 50 or 55, the way mothers do: is a closing door enough to make it climb?')
for stop in(45,50,55):
    H={}
    for c in cs:
        ages=np.arange(max(15,1990-c),stop+1); b=np.array([gf[c+a-1990,a-15] for a in ages]); h=hazard(b,0)
        for a,v in zip(ages[:-1],h[:-1]): H.setdefault(int(a),[]).append(v)
    A=np.array(sorted(H)); h=np.array([np.median(H[a]) for a in A]); print(f'   stop at {stop}: last ten years {s(A,h,stop-11,stop-2):+.3f}')
print('6. the chance of dying, same Finnish cohorts, 45 to 59')
L,ll=load('12ap.json'); ly=[int(v) for v in ll[0]]; iq=[i for i,v in enumerate(ll[3]) if 'Probab' in v][0]
for sx in('Males','Females'):
    j=ll[1].index(sx); out=[]
    for c in cs:
        ag=[a for a in range(45,60) if 1986<=c+a<=2025]
        if len(ag)<15: continue
        q=np.array([L[ly.index(c+a),j,ll[2].index(str(a)),iq] for a in ag])/1000; out.append(np.polyfit(ag,np.log(-np.log(1-q)),1)[0])
    print(f'   {sx}: median {np.median(out):.3f} a year, range {min(out):.3f}..{max(out):.3f}, n={len(out)}')
print('7. births the flat part stands on (Finland, fathers 42-59):',int(sum(gf[c+a-1990,a-15] for c in cs for a in range(max(42,1990-c),60) if c+a<=2025)))
print('8. births at this age as a share of births a year younger, same cohort (median)')
def ratio(g,cs,lo,ages): return ' '.join(f"{a}:{np.median([g[c+a-1990,a-lo]/g[c+a-1991,a-1-lo] for c in cs if c+a-1991>=0 and c+a<=2025 and g[c+a-1991,a-1-lo]>0]):.2f}" for a in ages)
print('   mothers',ratio(gm,range(1955,1972),15,range(34,47))); print('   fathers',ratio(gf,cs,15,range(36,58,1)))
print('9. birth expectancy (Baudisch and Alvarez 2021): how many years a child still to come has left to wait, on average')
def wait(g,cs,lo,hi,at,past):
    out={}
    for a in at:
        v=[]
        for c in cs:
            r=cohort(g,c,lo,hi)
            if r is None or r[0][0]>a: continue
            k=r[0]>=a; b=r[1][k]; v.append((np.sum(b*(r[0][k]-a+.5))+r[2]*(hi+1-a+past))/(b.sum()+r[2]))
        out[a]=round(float(np.median(v)),1)
    return out
print('   mothers',wait(gm,range(1955,1972),15,54,(25,30,35,40,45),0)); print('   fathers',wait(gf,cs,15,59,(30,35,42,45,50,55),4.4),' (men of 60 and over: a mean of 4.4 more years is my guess)')
print('   fathers, if that guess is 2 or 8:',wait(gf,cs,15,59,(42,50,55),2),wait(gf,cs,15,59,(42,50,55),8))
