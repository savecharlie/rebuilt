# Random sweep of the paper's model: how quiet can the base pair be while the vertex burns (VI-2)? how quiet one base flame (III-2)?
import numpy as np
from multiprocessing import Pool
from flames import *
def job(s):
    rng=np.random.default_rng(s); n=400
    K=rng.uniform(-5,5,n)*rng.choice([1,.2],n); t1=rng.uniform(.05,3,n); t2=rng.uniform(.05,3,n)
    return np.c_[K,t1,t2,describe(simulate(K,t1,t2,T=100,keep=15,seed=s))[0]]
def fade(s):   # same, but the vertex's coupling is K2 = K*f with f<1
    rng=np.random.default_rng(100+s); n=300
    K=rng.uniform(.3,4,n); f=rng.choice([1,.5,.2,.1,.05,.02],n); t1=rng.uniform(.05,.6,n); t2=rng.uniform(.05,3,n)
    return np.c_[f,K,t1,t2,describe(simulate(K,t1,t2,T=100,keep=15,seed=s,K2=K*f))[0]]
if __name__=='__main__':
    with Pool(8) as P: D=np.vstack(P.map(job,range(8),1)); F=np.vstack(P.map(fade,range(8),1))
    on=D[D[:,4]>.1]; q=np.maximum(on[:,3],on[:,5])/on[:,4]
    print('cases',len(D),'vertex alight',len(on),'| louder base flame / vertex: min %.3f, 1st pct %.3f'%(q.min(),np.percentile(q,1)),' at',np.round(on[q.argmin()],3))
    lo=np.minimum(D[:,3],D[:,5]); hi=np.minimum(np.maximum(D[:,3],D[:,5]),D[:,4]); ok=hi>.1; q=lo[ok]/hi[ok]
    print('one base flame / the quieter of the other two: min %.3f'%q.min(),' at',np.round(D[ok][q.argmin()],3))
    for f in (1,.5,.2,.1,.05,.02):
        G=F[F[:,0]==f]; v=(G[:,5]>.5)&(np.maximum(G[:,4],G[:,6])<.1*G[:,5]); print('vertex coupling x%.2f: VI-2 (both base flames under a tenth of the vertex) in %d of %d'%(f,v.sum(),len(G)))
