#!/usr/bin/env python3
"""Randomised version of search.py for large r: keeps at most `cap` piece-sets per region, visits cuts in random order,
stops at the first perfect partition and saves its cut tree. usage: rsearch.py r cap seed seconds"""
import sys,time,random,json
from search import *
sys.setrecursionlimit(10000)
r,cap,seed,secs=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4])
rng=random.Random(seed);A=F(6,r);memo={};T0=time.time()
def opts(t,m):
    if m==1:return {frozenset([t]):None}
    key=(t,m)
    if key in memo:return memo[key]
    if time.time()-T0>secs: print(f'r={r} cap={cap} seed={seed} timeout regions={len(memo)}',flush=True);sys.exit()
    R=fromsides(t);out={};C=[(ax,k) for ax in range(3) for k in range(1,m)];rng.shuffle(C)
    for ax,k in C:
        c=solve(R,ax,k*A)
        if c is None:continue
        lo,hi=cut(R,ax,c);a,b=(canon(lo),k),(canon(hi),m-k)
        if a[1]>b[1]:a,b=b,a
        O1=opts(*a)
        if not O1:continue
        O2=opts(*b);got=0
        for s1 in O1:
            for s2 in O2:
                if s1.isdisjoint(s2):
                    u=s1|s2
                    if u not in out:
                        out[u]=(ax,c,a,b,s1,s2);got+=1
                        if t==HEX: memo[key]=out;return out
                if got>=max(4,cap//6):break
            if got>=max(4,cap//6):break
        if len(out)>=cap:break
    memo[key]=out
    return out
HEX=(F(1),)*6
def tree(t,m,S):
    if m==1:return 0
    ax,c,a,b,s1,s2=memo[(t,m)][S]
    return [ax,str(c),[str(x) for x in t],[a[1],tree(*a,s1)],[b[1],tree(*b,s2)]]
if __name__=='__main__':
    O=opts(HEX,r)
    if not O: print(f'r={r} cap={cap} seed={seed} none regions={len(memo)} {time.time()-T0:.0f}s',flush=True)
    for S in O:
        n=side(S);print(f'r={r} cap={cap} seed={seed} FOUND n has {len(str(n))} digits: {str(n)[:40]}',flush=True)
        json.dump(dict(r=r,n=str(n),sides=[[str(x) for x in t] for t in S],tree=tree(HEX,r,S)),open(f'found_r{r}_{len(str(n))}d_s{seed}.json','w'))
        break
