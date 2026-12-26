#!/usr/bin/env python3
"""Perfect Sophie Taeuber-Arp partitions made only of straight through-cuts, found over the rationals.
Hexagon of side 1, area 6 (unit triangles). r pieces of area 6/r. A region is x0<=x<=x1, y0<=y<=y1, s0<=x+y<=s1, tight.
Each cut's position solves one quadratic with rational coefficients; keep it only if rational. Exact arithmetic throughout.
usage: search.py r [max_sets_per_region]"""
import sys, time
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, lcm
def sides(R):
    x0,x1,y0,y1,s0,s1=R; w,h=x1-x0,y1-y0; a=s0-x0-y0; d=x1+y1-s1
    return (a,w-a,h-d,d,w-d,h-a)
def area(R):
    x0,x1,y0,y1,s0,s1=R
    return 2*(x1-x0)*(y1-y0)-(s0-x0-y0)**2-(x1+y1-s1)**2
def tight(R):
    x0,x1,y0,y1,s0,s1=R
    while 1:
        N=(max(x0,s0-y1),min(x1,s1-y0),max(y0,s0-x1),min(y1,s1-x0),max(s0,x0+y0),min(s1,x1+y1))
        if N==(x0,x1,y0,y1,s0,s1): return N
        x0,x1,y0,y1,s0,s1=N
def canon(R):
    t=sides(R); u=t[::-1]
    return max(v[i:]+v[:i] for v in(t,u) for i in range(6))
def fromsides(t):            # a region with this side tuple, corner at origin
    a,b,c,d,e,f=t; w,h=a+b,c+d
    return (F(0),w,F(0),h,a,w+h-d)
def cut(R,ax,c):
    lo=list(R);hi=list(R);lo[2*ax+1]=c;hi[2*ax]=c
    return tight(lo),tight(hi)
def rsqrt(q):
    if q<0:return None
    n,d=isqrt(q.numerator),isqrt(q.denominator)
    return F(n,d) if n*n==q.numerator and d*d==q.denominator else None
def verts(R):
    x0,x1,y0,y1,s0,s1=R
    return [(s0-y0,y0),(s1-y1,y1),(x0,s0-x0),(x1,s1-x1),(x0,min(y1,s1-x0)),(x1,max(y0,s0-x1)),(x0,y1),(x1,y0)]
def solve(R,ax,A):           # c with area(below c)=A, or None if irrational
    x0,x1,y0,y1,s0,s1=R
    P=[(x0,s0-x0),(s0-y0,y0),(x1,s1-x1),(s1-y1,y1),(x1,y0) if s0<=x1+y0 else (x1,s0-x1),(x0,y1) if x0+y1<=s1 else (x0,s1-x0)]
    P=[(x,y) for x,y in P if x0<=x<=x1 and y0<=y<=y1 and s0<=x+y<=s1]
    bs=sorted({(p[0],p[1],p[0]+p[1])[ax] for p in P})
    g=lambda c: F(0) if c==bs[0] else area(cut(R,ax,c)[0])
    for u,v in zip(bs,bs[1:]):
        gu,gv=g(u),g(v)
        if gu<=A<=gv:
            if gu==A: return u
            if gv==A: return v
            m=(u+v)/2; gm=g(m); L=v-u   # g=gu+p t+q t^2, t in[0,1]
            q=2*(gu+gv-2*gm); p=gv-gu-q; k=gu-A
            if q==0: return u+L*(-k/p)
            D=rsqrt(p*p-4*q*k)
            if D is None: return None
            for t in((-p+D)/(2*q),(-p-D)/(2*q)):
                if 0<=t<=1: return u+L*t
    raise Exception(('no root',R,ax,A))
def run(r,cap=10**9):
    A=F(6,r)
    @lru_cache(None)
    def opts(t,m):           # {frozenset of leaf shapes: how}
        if m==1: return {frozenset([t]):None}
        R=fromsides(t); out={}
        for ax in range(3):
            for k in range(1,m):
                c=solve(R,ax,k*A)
                if c is None: continue
                lo,hi=cut(R,ax,c)
                O1=opts(canon(lo),k)
                if not O1: continue
                O2=opts(canon(hi),m-k)
                for s1 in O1:
                    for s2 in O2:
                        if s1.isdisjoint(s2):
                            u=s1|s2
                            if u not in out:
                                out[u]=(ax,c,k,s1,s2)
                                if len(out)>=cap: return out
        return out
    hexa=(F(1),)*6
    return opts(hexa,r),opts
def side(S): return lcm(*[x.denominator for t in S for x in t])
if __name__=='__main__':
    r=int(sys.argv[1]);cap=int(sys.argv[2]) if len(sys.argv)>2 else 10**9
    t=time.time();O,o=run(r,cap)
    b=sorted((side(S),i) for i,S in enumerate(O))
    print(f'r={r} perfect piece-sets={len(O)} regions={o.cache_info().currsize} smallest n={b[:5]} {time.time()-t:.1f}s',flush=True)
