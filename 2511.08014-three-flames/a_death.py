# Is the published "flickering death" point really dead? spectrum vs. simulation, and the rounding of the printed delays
import numpy as np
from flames import *; from spectrum import *
rng=np.random.default_rng(3)
g=[death_rate(5,3.37+a,2.28+b,N=32) for a in np.linspace(-.005,.005,5) for b in np.linspace(-.005,.005,5)]
print('growth over the rounding box of (3.37, 2.28): %.4f to %.4f'%(min(g),max(g)))
z0=1e-6*(rng.normal(size=(1,3))+1j*rng.normal(size=(1,3)))
Z=simulate(5,3.37,2.28,T=300,keep=200,z0=z0); a=np.abs(Z[:,0,0]); t=np.arange(len(a))*.01
print('growth measured from a 1e-6 start: %.4f'%np.polyfit(t,np.log(a),1)[0])
for T in (100,600): print('T',T,'rms amplitude from an 0.1 start',np.round(describe(simulate(5,3.37,2.28,T=T,keep=20,seed=2))[0][0],3))
