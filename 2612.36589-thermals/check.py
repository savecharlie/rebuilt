"""sdvz against answers I can compute by hand, then the thinning table with an uncertainty."""
import numpy as np, pickle
from loggers import sdvz, D
rng=np.random.default_rng(3)
t=np.arange(0,60000.)
A,P=1.2,25.
z=1.5*t - A*P/(2*np.pi)*np.cos(2*np.pi*t/P)
for k in (1,2,5,10):
    want=A/np.sqrt(2)*np.sinc(k/P); got=sdvz(t,z,k)[1]; assert abs(got-want)<2e-3,(k,got,want)
print("circling at 25 s: sd falls as sinc(k/P), reproduced for k=1,2,5,10")
z=np.round(np.cumsum(np.full(60000,1.5+np.pi/1000)))
print("perfectly smooth 1.5 m/s climb, altitude in whole metres: sd = %.2f at 1 s, %.2f at 5 s (true 0)"%(sdvz(t,z,1)[1],sdvz(t,z,5)[1]))
R=pickle.load(open(D+"/climbs.pkl","rb"))
days=sorted({r['day'] for r in R}); print("\nday, climbs, variability at 1 s, drop when thinned to 2 s and 5 s, change in mean climb at 5 s")
d2=[];d5=[]
for d in days:
    a=np.array([[c['g1'][1],c['g2'][1],c['g5'][1],c['g1'][0],c['g5'][0]] for r in R if r['day']==d for c in r['climbs']]); m=np.nanmean(a,0)
    d2.append(m[0]-m[1]); d5.append(m[0]-m[2]); print(f"  {d:16s}{len(a):6d}  {m[0]:.2f}  -{d2[-1]:.2f}  -{d5[-1]:.2f}   {m[4]-m[3]:+.3f}")
print("range over days: 2 s %.2f-%.2f, 5 s %.2f-%.2f m/s"%(min(d2),max(d2),min(d5),max(d5)))
T=.014*15; print("paper: 14 mm/s/yr x 15 yr = %.2f m/s; share of logs that would have to move from 5 s to 1 s to make all of it: %.0f-%.0f%%"%(T,100*T/max(d5),100*T/min(d5)))
T=.008*15; print("Plains: %.2f m/s; %.0f-%.0f%%"%(T,100*T/max(d5),100*T/min(d5)))
