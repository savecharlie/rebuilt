"""Before anything new: the paper's own Fig. 7 and Fig. 12 parameter sets, from 24 random starts each."""
import numpy as np, collections
from flames import *
P = [('I in-phase',-3.99,4.60,2.60),('II death',5.00,3.37,2.28),('III vertex dead',.45,.30,.20),('IV base together',2.88,4.50,4.10),
     ('V rotation',.25,2.20,2.20),('VI decoupled',-2.37,.60,1.73),('IV-2 C with one base',.25,2.20,3.40)]
S=24
par=np.repeat(np.array([p[1:] for p in P]),S,0)
Z=simulate(*par.T,T=250,dt=.01,seed=1)
amp,(lr,slr),(lc,slc),(cr,scr)=describe(Z)
for i,p in enumerate(P):
    c=collections.Counter()
    for s in range(i*S,(i+1)*S):
        lock=max(slr[s],slc[s],scr[s])<1e-2
        ph=tuple(int(round(x/15)*15)%360 for x in (lr[s],lc[s],cr[s])) if amp[s].min()>.02 else (int(round(lr[s]/15)*15)%360,'-','-')
        c[(tuple(np.round(amp[s],2)), ph if amp[s].max()>.02 else 'all dead', 'locked' if lock or amp[s].min()<.02 else 'drifting')]+=1
    print(p[0],p[1:]); [print('   ',n,k) for k,n in c.most_common(4)]
