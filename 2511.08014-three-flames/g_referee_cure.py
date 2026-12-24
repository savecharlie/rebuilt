# Outside referee for f_cure.py: JiTCDDE at K 2, vertex coupling 0.1 (the x0.05 row), t1 .14, t2 .50
import numpy as np
from jitcdde import jitcdde, y, t
K,k2,t1,t2,w=2,.1,.14,.5,10
nb={0:[(1,t2,k2),(2,t1,K)],1:[(0,t2,k2),(2,t2,k2)],2:[(0,t1,K),(1,t2,k2)]}; f=[]
for j in range(3):
    x,v=y(2*j),y(2*j+1); r=x*x+v*v
    f+= [(1-r)*x-w*v+sum(q*(y(2*k,t-d)-x) for k,d,q in nb[j]), (1-r)*v+w*x+sum(q*(y(2*k+1,t-d)-v) for k,d,q in nb[j])]
D=jitcdde(f,verbose=False); D.constant_past(0.1*np.random.default_rng(3).normal(size=6)); D.set_integration_parameters(rtol=1e-7,atol=1e-13)
D.step_on_discontinuities(); Y=np.array([D.integrate(s) for s in np.arange(D.t+100,D.t+120,.03)]); print('JiTCDDE rms L C R',np.round(np.sqrt((Y**2).reshape(len(Y),3,2).sum(2).mean(0)),3))
