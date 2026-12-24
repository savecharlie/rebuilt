"""Growth rates without simulating: Chebyshev collocation of the delay equation's generator.
death_rate   : largest Re(lambda) of the all-dead state (complex, 3-dim)
wave_rates   : the same for a rotating wave Z_j = A_j exp(i W t), perturbation in the rotating frame (real, 6-dim)"""
import numpy as np
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; D=np.outer(c,1/c)/(X-X.T+np.eye(N+1)); return D-np.diag(D.sum(1)), x
def interp_row(x, s):
    w=(-1.)**np.arange(len(x)); w[0]/=2; w[-1]/=2; d=s-x
    if np.any(np.abs(d)<1e-14): r=np.zeros(len(x)); r[np.argmin(abs(d))]=1; return r
    q=w/d; return q/q.sum()
def eigs(A0, terms, N=32):
    """y' = A0 y + sum B y(t-tau)"""
    n=len(A0); tm=max(t for _,t in terms); D,x=cheb(N); D=D*2/tm           # theta in [-tm,0], x=1 at theta=0
    M=np.kron(D,np.eye(n)).astype(complex if np.iscomplexobj(A0) or any(np.iscomplexobj(B) for B,_ in terms) else float)
    M[:n]=0; M[:n,:n]=A0
    for B,t in terms: M[:n]+=np.kron(interp_row(x,1-2*t/tm)[None],B)
    return np.linalg.eigvals(M)
P1=np.array([[0,0,1],[0,0,0],[1,0,0]],float); P2=np.array([[0,1,0],[1,0,1],[0,1,0]],float)   # order L,C,R
def death_rate(K,t1,t2,w=10.,a=1.,K2=None,N=48):
    k2=K if K2 is None else K2
    A=np.diag([a-K-k2,a-2*k2,a-K-k2]).astype(complex)+1j*w*np.eye(3)
    return eigs(A,[(K*P1+0j,t1),(k2*P2+0j,t2)],N).real.max()
def J(c): return np.array([[c.real,-c.imag],[c.imag,c.real]])
def wave_rates(K,t1,t2,A,W,w=10.,a=1.,N=32):
    """residual of the wave, and its eigenvalues sorted by real part (one is the free phase, exactly 0)"""
    A=np.asarray(A,complex); e1,e2=np.exp(-1j*W*t1),np.exp(-1j*W*t2)
    res=(a-2*K+1j*(w-W)-abs(A)**2)*A+K*e1*(P1@A)+K*e2*(P2@A)
    M0=np.zeros((6,6))
    for j in range(3):
        z=A[j]; M0[2*j:2*j+2,2*j:2*j+2]=J(a-2*K+1j*(w-W)-2*abs(z)**2)-np.array([[(z*z).real,(z*z).imag],[(z*z).imag,-(z*z).real]])
    ev=eigs(M0,[(K*np.kron(P1,J(e1)),t1),(K*np.kron(P2,J(e2)),t2)],N)
    return abs(res).max(), ev[np.argsort(-ev.real)]
