# Chase the least-unstable III-2 wave with an optimiser from many starts: does any sliver of it go stable?
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from b_nearest import branches, worst
def cost(p,n):
    K,t2=p
    if not(-3<K<1 and .02<t2<2.5): return 9.
    best=9.
    for W in branches(K,t2):
        r2=1-2*K-K*np.cos(W*t2); t1=t2+2*np.pi*n/W
        if r2>1e-4 and .02<t1<5: best=min(best,worst(K,t1,t2,[r2**.5,-r2**.5,0],W))
    return best
def run(a):
    s,n=a; rng=np.random.default_rng(s); c=[(rng.uniform(.3,1) if rng.random()<.8 else rng.uniform(-2,.3),rng.uniform(.03,2.4)) for _ in range(40)]
    p=min(c,key=lambda q:cost(q,n)); r=minimize(cost,p,args=(n,),method='Nelder-Mead',options=dict(maxfev=250,xatol=1e-6,fatol=1e-8)); K,t2=r.x
    return r.fun,K,t2,n
if __name__=='__main__':
    with Pool(12) as P: r=sorted(P.map(run,[(100*n+s+1000,n) for n in (-3,-2,-1,1,2,3) for s in range(16)],1))
    print('starts',len(r),' reached stability:',sum(x[0]<-1e-6 for x in r))
    for x in r[:6]:
        K,t2=x[1:3]; print('worst rate %.6f  K %.4f t2 %.4f n %d  r^2 %s'%(*x,[round(1-2*K-K*np.cos(W*t2),5) for W in branches(K,t2)]))
