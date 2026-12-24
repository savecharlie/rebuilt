# One worked setting each: true death with equal coupling, and VI-2 once the vertex's coupling fades. JiTCDDE referees the second.
import numpy as np
from flames import *; from spectrum import death_rate
g=[(death_rate(K,a,b,N=20),K,a,b) for K in (1.5,2,3,5) for a in np.arange(.08,.3,.03) for b in np.arange(.08,.4,.04)]
print('equal coupling, most firmly dead (rate,K,t1,t2):',np.round(min(g),3),'  dead settings %d of %d'%(sum(x[0]<0 for x in g),len(g)))
for f in (1,.3,.1,.05,.02):
    A=describe(simulate(np.full(12,2.),.14,.5,T=150,keep=20,seed=4,K2=2.*f))[0]; print('K 2, t1 .14, t2 .50, vertex coupling x%-4s L C R rms'%f,np.round(A.mean(0),3),'spread',np.round(A.std(0).max(),4))
