"""Exact check of every perfect hexagon the search printed: whole-number coordinates, equal areas, no overlap, total area
right, all shapes different. No floating point after the first rounding to a fraction."""
import sys,re
from fractions import Fraction as F
sys.path.insert(0,'.')
def tight(R):
    x0,x1,y0,y1,z0,z1=R
    while 1:
        N=(max(x0,z0-y1),min(x1,z1-y0),max(y0,z0-x1),min(y1,z1-x0),max(z0,x0+y0),min(z1,x1+y1))
        if N==(x0,x1,y0,y1,z0,z1): return N
        if N[0]>=N[1] or N[2]>=N[3] or N[4]>=N[5]: return None
        x0,x1,y0,y1,z0,z1=N
def area(R): x0,x1,y0,y1,z0,z1=R; return 2*(x1-x0)*(y1-y0)-(z0-x0-y0)**2-(x1+y1-z1)**2
def shape(R):
    x0,x1,y0,y1,z0,z1=R;w,h=x1-x0,y1-y0;a=z0-x0-y0;d=x1+y1-z1;t=(a,w-a,h-d,d,w-d,h-a);return max(v[i:]+v[:i] for v in(t,t[::-1]) for i in range(6))
def overlap(P,Q):
    R=tight(tuple((max,min)[i%2](P[i],Q[i]) for i in range(6)));return R is not None and area(R)>0
def images(P,n):
    from itertools import permutations
    for p in permutations(range(3)):
        for s in(1,-1):
            o=[]
            for x0,x1,y0,y1,z0,z1 in P:
                q=[(x0-n,x1-n),(y0-n,y1-n),(2*n-z1,2*n-z0)];q=[q[i] for i in p]
                if s<0:q=[(-b,-a) for a,b in q]
                o.append(tuple(v for t in q for v in t))
            yield tuple(sorted(o))
seen={}
for f in sys.argv[1:]:
    for l in open(f):
        if not l.startswith('PERFECT'): continue
        n=int(re.search(r'n=(\d+)',l)[1]);P=[]
        for b in re.findall(r'\[([^\]]+)\]',l):
            v=[F(float(x)*n).limit_denominator(1) for x in b.split(',')];assert all(abs(float(a)-float(x)*n)<1e-5*n**.5 for a,x in zip(v,b.split(',')))
            P.append(tuple(int(a) for a in v))
        r=len(P);hexa=(0,2*n,0,2*n,n,3*n)
        assert all(tight(R)==R and tight(tuple((max,min)[i%2](R[i],hexa[i]) for i in range(6)))==R for R in P),'outside or not tight'
        assert {area(R) for R in P}=={6*n*n//r} and r*(6*n*n//r)==6*n*n,'areas'
        assert not any(overlap(P[i],P[j]) for i in range(r) for j in range(i)),'overlap'
        assert len({shape(R) for R in P})==r,'repeat'
        seen.setdefault(min(images(P,n)),(n,P))
for k,(n,P) in sorted(seen.items(),key=lambda t:t[1][0]):
    print(f'side {n}, {len(P)} pieces of {6*n*n//len(P)}: VERIFIED exactly');print('    shapes',sorted(shape(R) for R in P))
