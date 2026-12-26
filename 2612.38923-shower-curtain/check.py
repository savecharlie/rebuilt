"""The model against the 3D runs in the paper's Table S5 (runs that never touched the stop), then the hem-weight questions."""
import numpy as np
from scipy.optimize import brentq
from curtain import shower,shape
def big(d):return d[np.argmax(abs(d))]*100
# name, water C, L/min, kg/m2, hem kg/m, free?, side gap m, their deflection cm
R=[('hot',40,9,.1,.02,0,.03,25.3),('cold10',10,9,.1,.02,0,.03,-9.9),('Q5 hot',40,5,.1,.02,0,.03,18.9),('Q15 25C',25,15,.1,.02,0,.03,12.0),('cotton',40,9,.22,.02,0,.03,14.4),('canvas',40,9,.35,.02,0,.03,10.2),
('hem .15',40,9,.1,.15,0,.03,8.7),('hem .30',40,9,.1,.30,0,.03,5.0),('gap 12',40,9,.1,.02,0,.12,13.1),('gap 8',40,9,.1,.02,0,.08,16.0),('cold5',5,9,.1,.02,0,.03,-16.4),('13C',13,9,.1,.02,0,.03,-5.5),('15C',15,9,.1,.02,0,.03,-1.9),('20C',20,9,.1,.02,0,.03,4.5),('25C',25,9,.1,.02,0,.03,9.0),('32C',32,9,.1,.02,0,.03,15.9),
('free canvas hot',40,9,.35,.02,1,.03,15.7),('free 5C',5,9,.1,.02,1,.03,-16.3),('free 5C Q5',5,5,.1,.02,1,.03,-17.1),('free 7.5C Q15',7.5,15,.1,.02,1,.03,-8.9),('free 10C',10,9,.1,.02,1,.03,-8.0),('free 11.5C',11.5,9,.1,.02,1,.03,-2.8),('free 12.5C',12.5,9,.1,.02,1,.03,-1.5),('free 15C',15,9,.1,.02,1,.03,8.7),('free 20C',20,9,.1,.02,1,.03,19.2),('free 25C',25,9,.1,.02,1,.03,28.8)]
E={0:[],1:[]}
for n,T,Q,r,m,f,w,th in R:
    me=big(shape(shower(T,Q,bool(f),wg=w),r,m)[1]);E[f].append(me-th);print(f'{n:16s} mine {me:6.1f}  theirs {th:6.1f}')
for f in E:print('free' if f else 'tucked','rms difference %.1f cm'%np.sqrt(np.mean(np.square(E[f]))),'mean %.1f'%np.mean(E[f]))
print('\nhem kg/m | free: hot 40 C, cm; turning temperature, C; push there, mean/vortex | tucked: hot, cm')
for m in(.02,.05,.1,.15,.2,.3,.5,1,3):
    hem=lambda T:shape(shower(T,9,True),.1,m)[1][0]
    T0=brentq(hem,1,24.9);s=shower(T0,9,True)
    print(f'{m:5.2f}  {hem(40)*100:6.1f}   {T0:5.1f}   {1+s["Pb"]/s["Pv"]:5.2f}   | {big(shape(shower(40),.1,m)[1]):6.1f}')
print('mean pressure is zero at %.1f C'%brentq(lambda T:(lambda s:s['Pb']+s['Pv'])(shower(T,9,True)),1,24.9))
z,d=shape(shower(brentq(lambda T:shape(shower(T,9,True))[1][0],1,24.9),9,True));print('at the turning point the middle sits %.1f cm in, at height %.2f m'%(d.max()*100,z[d.argmax()]))
print('\nfree hem again, vortex scaled by one number from the 25 C run (0.179 Pa theirs / model); that run and the canvas are not used to judge')
k=.179/shower(25,9,True)['Pv'];err=[]
for n,T,Q,r,m,f_,w,th in R:
    if not f_:continue
    s=shower(T,Q,True);old=shape(s,r,m)[1][0]*100;d=shape(dict(s,Pv=s['Pv']*k),r,m)[1]*100;new=d[0]   # at the hem: near the turning point the largest deflection jumps to the belly
    print(f'{n:16s} was {old:6.1f} now {new:6.1f} theirs {th:6.1f}   belly {d.max():5.1f}')
    if n not in('free 25C','free canvas hot'):err.append((old-th,new-th))
e=np.array(err);print('rms over %d runs: was %.1f, now %.1f cm; mean was %.1f, now %.1f; scale %.2f'%(len(e),*np.sqrt((e**2).mean(0)),*e.mean(0),k))
def hemk(T):s=shower(T,9,True);return shape(dict(s,Pv=s['Pv']*k))[1][0]
print('hem turns at %.1f C (was 17.2; their runs: between 12.5 and 15)'%brentq(hemk,1,24.9))
