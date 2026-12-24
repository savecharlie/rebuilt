# Outside referee: JiTCDDE (Ansmann), a different integrator, on the published death point: log-growth from a tiny start.
import numpy as np
from jitcdde import jitcdde, y, t
K,t1,t2,w=5,3.37,2.28,10
nb={0:[(1,t2),(2,t1)],1:[(0,t2),(2,t2)],2:[(0,t1),(1,t2)]}; f=[]
for j in range(3):
    x,v=y(2*j),y(2*j+1); r=x*x+v*v
    f+= [(1-r)*x-w*v+sum(K*(y(2*k,t-d)-x) for k,d in nb[j]), (1-r)*v+w*x+sum(K*(y(2*k+1,t-d)-v) for k,d in nb[j])]
D=jitcdde(f,verbose=False); D.constant_past(1e-6*np.random.default_rng(3).normal(size=6)); D.set_integration_parameters(rtol=1e-7,atol=1e-13)
D.step_on_discontinuities(); T=np.arange(D.t+60,D.t+160,.5); a=[np.linalg.norm(D.integrate(s)) for s in T]
print('JiTCDDE growth rate at (5, 3.37, 2.28): %.4f'%np.polyfit(T,np.log(a),1)[0])
