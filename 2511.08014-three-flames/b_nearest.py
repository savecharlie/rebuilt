# How far from stable is mode III-2? Least-unstable wave; the same detector must pass mode III, which is known stable.
import numpy as np
from multiprocessing import Pool
from spectrum import wave_rates
from scipy.optimize import brentq
def worst(*a):
    ev=wave_rates(*a,N=18)[1]; return np.delete(ev,np.argmin(abs(ev))).real.max()     # drop the free phase, keep the worst of the rest
def branches(K,t):
    W=np.linspace(10-abs(K)-.01,10+abs(K)+.01,801); f=lambda W:10+K*np.sin(W*t)-W; g=f(W)
    return [brentq(f,W[j],W[j+1]) for j in np.where(g[:-1]*g[1:]<0)[0]]
def one(p):
    K,t2,which=p; out=[]
    for W in branches(K,t2):
        r2=1-2*K-K*np.cos(W*t2)
        if r2<.01: continue
        if which=='III':     # vertex dead: antiphase over the BASE delay; the waist delay is free
            for tw in np.arange(.55,3,.5)*t2: out.append((worst(K,t2,tw,[r2**.5,0,-r2**.5],W),K,t2,tw,r2**.5,0))
        else:
            for n in (-2,-1,1,2):
                t1=t2+2*np.pi*n/W
                if .02<t1<=3: out.append((worst(K,t1,t2,[r2**.5,-r2**.5,0],W),K,t1,t2,r2**.5,n))
    return out
if __name__=='__main__':
    Ks=np.r_[np.arange(-2,0,.25),np.arange(.04,1,.04)]
    with Pool(8) as P:
        for which in ('III','III-2'):
            r=sum(P.map(one,[(K,t,which) for K in Ks for t in np.arange(.03,1.6,.06)],chunksize=10),[]); r.sort()
            print(which,'waves',len(r),'stable',sum(x[0]<-1e-3 for x in r),'| least unstable (rate,K,t1,t2,r,n):'); [print('   ',np.round(x,3)) for x in r[:3]]
