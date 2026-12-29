import numpy as np, falcon as F
from scipy.optimize import brentq
B=F.bird(1.0); th=np.radians
F.P=brentq(lambda p:F.drag(B,82.9,B['W']*np.cos(th(45)),1.0,p)[0]-6.94,-.5,2)
print('fitted p =',round(F.P,3))
open('p.txt','w').write(str(F.P))
print('printed top speeds at 15,30,45,90: 43 67 83 101;  mine:',[round(float(F.VE(B,th(a))),1) for a in (15,30,45,90)])
for m,v in((0.5,89),(2.0,112)): print(f'mass {m}: printed {v}, mine {F.VE(F.bird(m),th(90)):.1f}')
T=F.table(B)
for a,tp,yp in((15,38,322),(90,16,1140)):
    v=.95*F.VE(B,th(a)); s=np.arange(0,2500,1.0); n=len(s)
    V=15.;t=0
    lo,hi=100,2499
    for _ in range(14):
        mid=(lo+hi)//2; tt,vv=F.fly(B,T,s[:mid],np.full(n,np.sin(th(a))),np.full(n,np.cos(th(a))),np.zeros(n))
        lo,hi=(mid,hi) if vv<v else (lo,mid)
    print(f'{a} deg to 95% top speed: printed {tp} s and {yp} m down; mine {tt:.1f} s and {mid*np.sin(th(a)):.0f} m')
