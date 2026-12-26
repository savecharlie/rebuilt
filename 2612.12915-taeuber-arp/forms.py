#!/usr/bin/env python3
"""For every arrangement ("form") of r pieces seen on small hexagons: slide its cuts until all r areas are equal, over the
reals, side 1. Then name the answer: rational or not, congruent pieces or not. A rational answer with r different shapes
would be a perfect partition. usage: forms.py r file.bin [file.bin ...]"""
import sys,time,collections,numpy as np
from fractions import Fraction as F
INF=float('inf'); HEXA=(0.,2.,0.,2.,1.,3.)
def tight(R):
    x0,x1,y0,y1,s0,s1=R
    for _ in range(6):
        N=(max(x0,s0-y1),min(x1,s1-y0),max(y0,s0-x1),min(y1,s1-x0),max(s0,x0+y0),min(s1,x1+y1))
        if N==(x0,x1,y0,y1,s0,s1): break
        x0,x1,y0,y1,s0,s1=N
    return N
def lens(R):   # length of the side lying on each of the six bounds x0,x1,y0,y1,s0,s1
    x0,x1,y0,y1,s0,s1=R; a=s0-x0-y0; d=x1+y1-s1; w=x1-x0; h=y1-y0
    return (h-a,h-d,w-a,w-d,a,d)
def area(R):
    x0,x1,y0,y1,s0,s1=R; return 2*(x1-x0)*(y1-y0)-(s0-x0-y0)**2-(x1+y1-s1)**2
def ends(R):   # the two end points of the side on each bound
    x0,x1,y0,y1,s0,s1=R
    return ((x0,s0-x0),(x0,min(y1,s1-x0))),((x1,max(y0,s0-x1)),(x1,s1-x1)),((s0-y0,y0),(min(x1,s1-y0),y0)),((max(x0,s0-y1),y1),(s1-y1,y1)),((x0,s0-x0),(s0-y0,y0)),((s1-y1,y1),(x1,s1-x1))
def form(P,n):
    """segments (maximal straight cuts), Y points, and which segment bounds which piece"""
    hx=(0,2*n,0,2*n,n,3*n); E=collections.defaultdict(list)
    for i,R in enumerate(P):
        L=lens(R);e=ends(R)
        for b in range(6):
            if L[b]>0 and R[b]!=hx[b]:
                k=0 if b//2 else 1   # coordinate along the line: y for x-lines, x otherwise
                u,v=sorted((e[b][0][k],e[b][1][k])); E[(b//2,R[b])].append((u,v,i,b))
    segs=[];B=[[None]*6 for _ in P]
    for (ax,c),l in sorted(E.items()):
        l.sort();cur=None
        for u,v,i,b in l:
            if cur is None or u>cur[3]: cur=[ax,c,u,v];segs.append(cur)
            cur[3]=max(cur[3],v);B[i][b]=len(segs)-1
    pts=collections.defaultdict(list)
    for j,(ax,c,u,v) in enumerate(segs):
        for t in(u,v):
            p=(c,t) if ax==0 else (t,c) if ax==1 else (t,c-t)
            pts[p].append(j)
    Y=[]
    for p,js in pts.items():
        if len(js)==3 and len({segs[j][0] for j in js})==3:
            x,y=p
            if 0<x<2*n and 0<y<2*n and n<x+y<3*n: Y.append(tuple(sorted(js)))
    return segs,Y,B
def solve(segs,Y,B,n):
    r=len(B);S=len(segs)
    if S!=r-1+len(Y): return None
    axs=[s[0] for s in segs];c=np.array([s[1]/n for s in segs])
    use=[(i,b,B[i][b]) for i in range(r) for b in range(6) if B[i][b] is not None]
    def ev(c):
        A=np.zeros(r);J=np.zeros((S+1,S));mn=INF;Rs=[]
        for i in range(r):
            q=list(HEXA)
            for b in range(6):
                j=B[i][b]
                if j is not None:q[b]=c[j]
            R=tight(q);L=lens(R);A[i]=area(R);Rs.append(R)
            for b in range(6):
                j=B[i][b]
                if j is not None:
                    if abs(R[b]-c[j])>1e-12: mn=min(mn,-abs(R[b]-c[j]))
                    mn=min(mn,L[b]);J[i,j]+=2*L[b]*(1 if b&1 else -1)
            mn=min(mn,R[1]-R[0],R[3]-R[2],R[5]-R[4])
        for k,(p,q,s) in enumerate(Y): J[r+k,p]=J[r+k,q]=1;J[r+k,s]=-1
        return A,J,mn,Rs
    A,J,mn,Rs=ev(c)
    if mn<0 or abs(A.sum()-6)>1e-9: return None
    A0=A.copy();t=0.;dt=.25;tgt=np.full(r,6/r)
    while t<1:
        t2=min(1,t+dt);goal=A0+(tgt-A0)*t2;d=c.copy();ok=False
        for _ in range(12):
            A,J,mn,_r=ev(d);res=np.concatenate([A-goal,[d[p]+d[q]-d[s] for p,q,s in Y]])
            if np.abs(res).max()<1e-13: ok=mn>-1e-9;break
            try: st=np.linalg.lstsq(J,-res,rcond=None)[0]
            except Exception: break
            if not np.isfinite(st).all() or np.abs(st).max()>1: break
            d=d+st
        else: ok=np.abs(res).max()<1e-11 and mn>-1e-9
        if ok: c=d;t=t2;dt=min(.5,dt*2)
        else:
            dt/=2
            if dt<1e-4: return False
    A,J,mn,Rs=ev(c)
    return c,Rs,mn,np.linalg.matrix_rank(J,tol=1e-7)
def shape(R):
    L=lens(R);t=(L[4],L[2],L[1],L[5],L[3],L[0]);t=tuple(round(float(x),7)+0. for x in t);u=t[::-1]
    return max(v[i:]+v[:i] for v in(t,u) for i in range(6))
def rat(x):
    f=F(float(x)).limit_denominator(5000);return f if abs(float(f)-x)<1e-10 else None
def syms(R):
    """12 images of a region under the hexagon's symmetries (centred coordinates)"""
    x0,x1,y0,y1,s0,s1=R;a=(x0-1,x1-1);b=(y0-1,y1-1);c=(2-s1,2-s0)  # u+v+w=0 with w=-(s-2)
    from itertools import permutations
    for p in permutations((a,b,c)):
        yield p; yield tuple((-v,-u) for u,v in p)
def cansol(Rs):
    g=[list(syms(R)) for R in Rs]
    return min(tuple(sorted(tuple(round(float(z),6)+0. for q in g[i][k] for z in q) for i in range(len(Rs)))) for k in range(12))
def images(P,n):
    from itertools import permutations
    for p in permutations(range(3)):
        for neg in(0,1):
            O=[]
            for x0,x1,y0,y1,s0,s1 in P:
                q=[(x0-n,x1-n),(y0-n,y1-n),(2*n-s1,2*n-s0)];q=[q[i] for i in p]
                if neg:q=[(-v,-u) for u,v in q]
                O.append((q[0][0]+n,q[0][1]+n,q[1][0]+n,q[1][1]+n,2*n-q[2][1],2*n-q[2][0]))
            yield O
def keyof(f):
    segs,Y,B=f
    return (tuple(s[0] for s in segs),tuple(sorted(Y)),tuple(sorted(tuple(-1 if x is None else x for x in b) for b in B)))
def work(a): return solve(*a)
def main():
    import pickle,multiprocessing as mp
    r=int(sys.argv[1]);seen=set();sol={};T=time.time();tot=collections.Counter();pool=mp.Pool(3)
    for fn in sys.argv[2:]:
        n=int(fn.split('_')[-2].split('/')[-1]);todo=[];count=0;fh=open(fn,'rb');ns=len(sol);raw=set()
        while 1:
          b=fh.read(24*r*20000)
          if not b: break
          D=np.frombuffer(b,np.int32).reshape(-1,r,6);count+=len(D)
          for P in D.tolist():
            f=form(P,n)
            if len(f[0])!=r-1+len(f[1]): tot['special']+=1;continue
            k=hash(keyof(f))
            if k in seen: continue
            for O in images(P,n): seen.add(hash(keyof(form(O,n))))
            todo.append((*f,n))
        for z in pool.imap_unordered(work,todo,20):
            if not z: tot['no solution in this form' if z is False else 'bad start']+=1;continue
            c,Rs,mn,rk=z;tot['solved']+=1
            if rk<len(c): tot['DEPENDENT']+=1
            sol.setdefault(cansol(Rs),(c,Rs,mn,rk,len(c)))
        print(f'{fn.split("/")[-1]}: {count} partitions, +{len(todo)} forms up to symmetry, +{len(sol)-ns} new equal-area cuttings, {time.time()-T:.0f}s',flush=True)
    print(dict(tot));k=collections.Counter()
    for c,Rs,mn,rk,S in sol.values():
        q=all(rat(x) is not None for x in c);d=len({shape(R) for R in Rs});k[(q,d)]+=1
        if q and d==r: print('PERFECT',[str(rat(x)) for x in c],Rs)
    if len(sys.argv)>2: pickle.dump(list(sol.values()),open(f'runs/forms_r{r}.pkl','wb'))
    print(f'r={r}: {len(sol)} equal-area cuttings up to symmetry')
    for (q,d),m in sorted(k.items()): print(f'   {"rational  " if q else "irrational"} with {d} different shapes: {m}')
    pickle.dump(list(sol.values()),open(f'runs/forms_r{r}.pkl','wb'))
if __name__=='__main__': main()
