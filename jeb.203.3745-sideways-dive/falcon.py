"""Tucker's 'ideal falcon' (J. Exp. Biol. 201:403, 1998), rebuilt from its Table 1 and eqs 2-3, 10-12, 25-26.
One thing is mine: how profile drag falls with Reynolds number. The paper points to Tucker 1987 for that, which I
have not read. I use CDpr(Re) = CDpr(1e5) * (Re/1e5)**-p up to Re = 5e5 (flat above, as the paper says), and p is
fitted to ONE printed number (total drag 6.94 N at 82.9 m/s, 45 degrees). Every other printed number is then a test."""
import numpy as np
g=9.81; rho=1.23; mu=17.8e-6
def bird(m=1.0,CDpar=0.18):
    c=m**(1/3)
    return dict(m=m,W=m*g,bmax=1.218*c,bmin=0.0844*c,Smax=0.192*c*c,Sb=0.00838*c*c,CDpar=CDpar)
P=0.2
def drag(B,V,L,k=1.0,p=None):
    """minimum drag over wing span, for lift L (N) at speed V; k multiplies PARASITE drag only (a turned head)"""
    p=P if p is None else p
    V=np.atleast_1d(np.asarray(V,float)); L=np.broadcast_to(np.asarray(L,float),V.shape)
    b=np.linspace(0.1*B['bmax'],B['bmax'],160)[:,None]
    q=0.5*rho*V**2
    S=B['Smax']*(b-B['bmin'])/(B['bmax']-B['bmin'])
    CL=L/(q*S)
    cl=np.maximum(CL,0.53)
    chord=B['Smax']/B['bmax']; Re=np.clip(rho*chord*V/mu,2e4,5e5)
    CDpr=(0.0512-0.084*cl+0.0792*cl**2)*(Re/1e5)**(-p)
    D=1.1*L**2/(np.pi*q*b**2)+q*S*CDpr
    D=np.where(CL>1.6,1e9,D)
    return D.min(0)+k*q*B['Sb']*B['CDpar']
def VE(B,th,k=1.0):
    V=np.linspace(12,220,2600)
    f=B['W']*np.sin(th)-drag(B,V,B['W']*np.cos(th),k)
    i=np.where((f[:-1]>0)&(f[1:]<=0))[0]
    return V[i[-1]] if len(i) else np.nan
def table(B):
    """drag lookup on (V, L) so a dive integrates fast"""
    Vs=np.linspace(8,190,365); Ls=np.linspace(0,8*B['W'],81)
    base=np.array([drag(B,Vs,l,0.0) for l in Ls])   # wings only
    return Vs,Ls,base
def fly(B,T,s,sin_th,cos_th,curv,k=1.0,V0=15.0):
    """march along a path given by arc length s, its slope and its sideways curvature. k: number or function of time.
    returns time, final speed"""
    Vs,Ls,base=T; V=V0;t=0.0
    dV=Vs[1]-Vs[0]; dL=Ls[1]-Ls[0]
    for i in range(len(s)-1):
        ds=s[i+1]-s[i]
        L=np.hypot(B['W']*cos_th[i],B['m']*V*V*curv[i])
        x=min(max((V-Vs[0])/dV,0),len(Vs)-1.001);y=min(L/dL,len(Ls)-1.001);a=int(x);c=int(y);x-=a;y-=c
        w=(base[c,a]*(1-x)+base[c,a+1]*x)*(1-y)+(base[c+1,a]*(1-x)+base[c+1,a+1]*x)*y
        kk=k(t) if callable(k) else k
        D=w+kk*0.5*rho*V*V*B['Sb']*B['CDpar']
        acc=g*sin_th[i]-D/B['m']
        V2=max(V*V+2*acc*ds,64.0); Vn=np.sqrt(V2); t+=2*ds/(V+Vn); V=Vn
    return t,V
