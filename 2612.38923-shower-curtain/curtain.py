"""The hanging-curtain model of arXiv:2612.38923 (S. L. Bore), rebuilt from its supplement, Eqs. S5-S25. SI units; inward is positive."""
import numpy as np
from scipy.optimize import brentq
g=9.81;RA=1.184;CP=1005;RW=997;CD=np.pi/(np.pi+2);VT=4.03;D=1e-3;HD=276
def shower(Tw=40,Q=9,free=False,Troom=25,L=1.,W=1.,Hrod=2.,Hs=1.8,wg=.03,Hceil=2.4,hbot=.08):
    """Air side of the model: mean vortex suction Pv, vented factor eta, stall warming dT, mean buoyancy suction Pb."""
    hb=hbot if free else 0.;H=Hrod-hb;q=Q/6e4;Tr=Troom+273.15;ws=2*wg
    Aside=ws*H;Abot=W*hb;Atop=W*(Hceil-Hrod);Aout=Atop/2;K=4*(1+CD*Aside/(L*W/2))**2
    Pv=RW*q*g*Hs/(K*VT*L*W);Uv=np.sqrt(4*Pv/RA)
    lo=lambda z:2/3*ws*(z-hb)**1.5+Abot*np.sqrt(z);hi=lambda z:Aout*np.sqrt(Hrod-z)+2/3*ws*(Hrod-z)**1.5
    zN=brentq(lambda z:lo(z)-hi(z),hb+1e-9,Hrod-1e-9);eta=(2*zN-Hrod-hb)/H
    dT=.3*(Tw-Troom)
    for _ in range(200):
        Qs=CD*np.sqrt(2*g*abs(dT)/Tr)*lo(zN);Qex=np.hypot(.5*CD*(Aside+Abot+Atop)*Uv,Qs)
        N=HD*6*q*Hs/(VT*D)/(RA*CP*Qex);dT=.5*dT+.5*N/(1+N)*(Tw-Troom)
    return dict(H=H,K=K,Pv=Pv,Uv=Uv,eta=eta,dT=dT,Qex=Qex,Pb=.5*eta*RA*g*H*dT/Tr,free=free)
def shape(s,rho=.1,mhem=.02,n=4001):
    """Heights above the hem and inward deflection of the curtain (m), by integrating S21 on a fine grid."""
    H=s['H'];t=np.linspace(0,1,n)**2;z=t*H   # finer near the hem, where the tension is smallest
    p=s['Pv']*2*np.sin(np.pi*t)**2+s['Pb']*(1+(1-2*t)/s['eta'])
    cum=lambda f:np.r_[0,np.cumsum((f[1:]+f[:-1])/2*np.diff(z))]
    T=g*(mhem+rho*z);I=cum(cum(p)/T);J=cum(1/T);d=I[-1]-I
    if not s['free']:d-=I[-1]*(1-J/J[-1])
    return z,d
if __name__=='__main__':
    s=shower();f=shower(free=True);c=shower(10)
    print('                     mine     paper')
    for n,a,b in(('Kloop tucked',s['K'],5.26),('Kloop free',f['K'],5.21),('Pv, Pa',s['Pv'],.125),('Uv, m/s',s['Uv'],.65),('eta tucked',s['eta'],.79),('eta free',f['eta'],.44),
                 ('eta, 8 cm gaps',shower(wg=.08)['eta'],.46),('eta, 12 cm gaps',shower(wg=.12)['eta'],.34),('Kloop, 8 cm gaps',shower(wg=.08)['K'],7.74),('Kloop, 12 cm gaps',shower(wg=.12)['K'],10.07),
                 ('dTin 40 C, K',s['dT'],6.87),('dTin 10 C, K',c['dT'],-6.87),('Ri',s['Pb']/s['Pv'],1.69),('Qex, m3/s',s['Qex'],.110)):print(f'{n:18s}{a:8.3f}{b:9.3f}')
