"""Three ways to dive on something R metres away, down a plane tilted alpha. Builds on falcon.py (Tucker 1998).
(Looked first: Mills et al. 2018, PLOS Comput Biol, simulate steering at dodging prey; nothing found prices the head turn.)
 stare : straight line, head turned the whole way (parasite drag x k)
 spiral: Tucker's ideal path (log spiral at 40 deg until dead level with the prey, then straight), head straight
 glance: straight line, head straight, turned for 0.33 s out of every `every` seconds (0.33 s: Kane & Zamani 2014)
 blind : straight line, head straight, never looks. Nobody can beat this one; it is the ruler."""
import numpy as np, falcon as F
F.P=float(open('p.txt').read())
PSI=np.radians(40)
def spiral(R,al,ds=2.0,psi=PSI,turn=np.pi/2):
    r1=R*np.exp(-turn/np.tan(psi)); Ls=(R-r1)/np.cos(psi); n=int(Ls/ds)
    s=np.linspace(0,Ls,n+1); r=R-s*np.cos(psi); th=np.pi+np.log(r/R)*np.tan(psi)
    u=-r*np.cos(th)                       # distance uphill of the prey, in the tilted plane
    sl=np.clip(-np.gradient(u,s)*np.sin(al),-1,1); cur=np.sin(psi)/r
    m=max(int(r1/ds),2); s2=Ls+np.linspace(0,r1,m+1)[1:]
    return np.r_[s,s2],np.r_[sl,np.full(m,np.sin(al)*u[-1]/r1)],np.r_[cur,np.zeros(m)]
def run(B,T,R,al,k,every=2.0,glance=0.33,V0=15.0,ds=2.0):
    n=int(R/ds); s=np.linspace(0,R,n+1); o=np.ones(n+1); S,C=np.sin(al)*o,np.cos(al)*o
    st=lambda kk:F.fly(B,T,s,S,C,0*o,kk,V0)
    sp,sl,cu=spiral(R,al,ds)
    return dict(stare=st(k),spiral=F.fly(B,T,sp,sl,np.sqrt(1-sl**2),cu,1.0,V0),glance=st(1+(k-1)*glance/every),blind=st(1.0),extra=sp[-1]/R)
def shake():
    """Does the answer survive changing what I assumed? 1500 m, 30 degrees."""
    def row(name,m=1.0,cd=0.18,V0=15.0,p=None,dist=1500,a=30,turn=np.pi/2,every=2.0,psi=40):
        F.P=float(open('p.txt').read()) if p is None else p
        B=F.bird(m,cd);T=F.table(B);al=np.radians(a);ds=3.0
        n=int(dist/ds);s=np.linspace(0,dist,n+1);o=np.ones(n+1);S,C=np.sin(al)*o,np.cos(al)*o
        sp,sl,cu=spiral(dist,al,ds,np.radians(psi),turn);ts=F.fly(B,T,sp,sl,np.sqrt(1-sl**2),cu,1.0,V0)[0]
        st=lambda k:F.fly(B,T,s,S,C,0*o,k,V0)[0]
        lo,hi=1.0,20.
        for _ in range(13):
            mid=(lo+hi)/2; lo,hi=(mid,hi) if st(mid)<ts else (lo,mid)
        gl=[st(1+(k-1)*.33/every) for k in (2,3,6)]
        print(f"{name:42s} break-even {mid:4.2f} | curve {ts:5.1f} blind {st(1):5.1f} | k=2,3,6: stare "+' '.join(f'{st(k):5.1f}' for k in (2,3,6))+' glance '+' '.join(f'{x:5.1f}'+('*' if x>ts else ' ') for x in gl))
    row('as published (1 kg, CD 0.18)')
    row('0.6 kg, a small male',m=.6); row('body drag 0.11 (his 2000 value)',cd=.11); row('body drag 0.07',cd=.07)
    row('starts at 9 m/s',V0=9.); row('starts at 40 m/s',V0=40.)
    row('wing drag does not fall with speed (p=0)',p=0.); row('wing drag falls faster (p=0.8)',p=.8)
    row('sharp eye at 45 degrees',psi=45); row('sharp eye at 30 degrees',psi=30)
    row('leaves the spiral earlier (45 deg of turn)',turn=np.pi/4); row('leaves it later (135 deg)',turn=.75*np.pi)
    row('one glance every second',every=1.); row('one glance every 5 s',every=5.)
def his_terms():
    """Tucker 2000 (203:3745) sets both routes at the SAME slope and top speed, and the starer straightens its head for
    the last r1. Break-even total-drag ratio: his 1/cos^2(40) = 1.70, or 1.8 exact. Same thing with the curve's own slope."""
    psi=PSI; print('his approximation 1/cos^2: %.2f'%(1/np.cos(psi)**2))
    B=F.bird(1.0); r=np.linspace(np.exp(-np.pi/2/np.tan(psi)),1,20001); th=np.pi+np.log(r)*np.tan(psi)
    head=(np.pi-th)-psi                          # heading, measured from straight down the slope
    f=np.cos(head); print('slope factor along the curve: start %.2f, best %.2f, end %.2f'%(f[-1],f.max(),f[0]))
    print('same approximation, curve at its own slope: %.2f'%((np.trapz(1/np.sqrt(f),r)/(r[-1]-r[0])/np.cos(psi))**2))
    T=F.table(B)
    for R in (700,1500,3000):
        for a in (30,45):
            al=np.radians(a);ds=3.0;n=int(R/ds);s=np.linspace(0,R,n+1);o=np.ones(n+1);r1=R*np.exp(-np.pi/2/np.tan(psi))
            sp,sl,cu=spiral(R,al,ds);ts=F.fly(B,T,sp,sl,np.sqrt(1-sl**2),cu)[0]
            cut=int((R-r1)/ds)
            def st(k):
                t1,v1=F.fly(B,T,s[:cut+1],np.sin(al)*o,np.cos(al)*o,0*o,k); return t1+F.fly(B,T,s[cut:],np.sin(al)*o,np.cos(al)*o,0*o,1.0,v1)[0]
            lo,hi=1.,12.
            for _ in range(13):
                m=(lo+hi)/2;lo,hi=(m,hi) if st(m)<ts else (lo,m)
            g=lambda k:F.fly(B,T,s,np.sin(al)*o,np.cos(al)*o,0*o,1+(k-1)*.165)[0]
            print(f'{R} m, {a} deg: curve {ts:.1f} s | stare, head straight at the end, k=2,3,4,6: '+' '.join('%.1f'%st(k) for k in (2,3,4,6))+f' | break-even {m:.2f} | glance k=2,4,6: '+' '.join('%.1f'%g(k) for k in (2,4,6)))
def export(R=1500,a=30):
    """positions against time for the page: each bird's time at 41 equal steps of its own path, k = 1 .. 6. The starer straightens its head for the last r1, as in 203:3745"""
    import json
    B=F.bird(1.0);T=F.table(B);al=np.radians(a);ds=3.0;N=40
    n=int(R/ds);s=np.linspace(0,R,n+1);o=np.ones(n+1);S,C=np.sin(al)*o,np.cos(al)*o
    def times(s,sl,co,cu,k): return [round(F.fly(B,T,s[:i+1],sl,co,cu,k)[0],2) if i else 0 for i in np.linspace(0,len(s)-1,N+1).astype(int)]
    ks=[1+.25*i for i in range(21)]
    sp,sl,cu=spiral(R,al,ds);r1=R*np.exp(-np.pi/2/np.tan(PSI));xy=[]
    for i in np.linspace(0,len(sp)-1,N+1).astype(int):
        L=(R-r1)/np.cos(PSI); r=R-min(sp[i],L)*np.cos(PSI); th=np.pi+np.log(r/R)*np.tan(PSI); f=max(0,sp[i]-L)
        x,y=r*np.cos(th),r*np.sin(th); q=1-f/r1 if f else 1; xy.append([round(x*q),round(y*q)])
    cut=int((R-R*np.exp(-np.pi/2/np.tan(PSI)))/ds)
    def stare(k):
        out=[]
        for i in np.linspace(0,n,N+1).astype(int):
            t1,v1=F.fly(B,T,s[:min(i,cut)+1],S,C,0*o,k) if i else (0,15.); out.append(round(t1+(F.fly(B,T,s[cut:i+1],S,C,0*o,1.0,v1)[0] if i>cut else 0),2))
        return out
    json.dump(dict(R=R,ks=ks,stare=[stare(k) for k in ks],glance=[times(s,S,C,0*o,1+(k-1)*.165) for k in ks],
      spiral=times(sp,sl,np.sqrt(1-sl**2),cu,1.0),xy=xy),open('race.json','w'),separators=(',',':'))
if __name__=='__main__' and 'his' in __import__('sys').argv: his_terms()
elif __name__=='__main__' and 'export' in __import__('sys').argv: export()
elif __name__=='__main__' and 'shake' in __import__('sys').argv: shake()
elif __name__=='__main__':
    B=F.bird(1.0);T=F.table(B)
    print('spiral route / straight: %.3f'%run(B,T,1500,.26,2)['extra'])
    print(' R(m) tilt  k  |  stare spiral glance  blind (s) | stare against spiral | end speeds')
    for R in (300,700,1500,3000):
        for a in (15,30,45,60):
            for k in (1.5,2.0,2.5):
                r=run(B,T,R,np.radians(a),k,ds=3.0)
                w='stare ' if r['stare'][0]<r['spiral'][0] else 'SPIRAL'
                print(f"{R:5d} {a:4d} {k:4.1f} | "+' '.join(f"{r[q][0]:6.1f}" for q in('stare','spiral','glance','blind'))+f"  | {w} by {abs(r['stare'][0]-r['spiral'][0]):4.1f} s | "+' '.join(f"{r[q][1]:4.0f}" for q in('stare','spiral','glance')))
    print('\nbreak-even k (drag multiplier above which the spiral beats the stare)')
    for R in (300,700,1500,3000,20000):
        row=[];ds=4.0 if R<9999 else 25.
        for a in (15,30,45,60):
            al=np.radians(a); sp,sl,cu=spiral(R,al,ds); ts=F.fly(B,T,sp,sl,np.sqrt(1-sl**2),cu)[0]; lo,hi=1.0,12.0
            n=int(R/ds); s=np.linspace(0,R,n+1);o=np.ones(n+1)
            for _ in range(13):
                m=(lo+hi)/2; t=F.fly(B,T,s,np.sin(al)*o,np.cos(al)*o,0*o,m)[0]
                lo,hi=(m,hi) if t<ts else (lo,m)
            row.append('%.2f'%m if m<11.9 else '>12')
        print(R,row)
