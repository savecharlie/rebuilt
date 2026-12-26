"""Three cuttings of the hexagon into equal areas, checked in whole numbers before they are drawn."""
import subprocess
from fractions import Fraction as F
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from forms import tight,area,lens
def cells(R):
    x0,x1,y0,y1,s0,s1=R
    return [(x,y,t) for y in range(y0,y1) for x in range(x0,x1) for t in(0,1) if s0<=x+y+t and x+y+t+1<=s1]
def shape(R):
    L=lens(R);t=(L[4],L[2],L[1],L[5],L[3],L[0]);return max(v[i:]+v[:i] for v in(t,t[::-1]) for i in range(6))
def check(P,n):
    c=[z for R in P for z in cells(R)]; H=cells((0,2*n,0,2*n,n,3*n))
    assert len(c)==len(set(c)) and set(c)==set(H),'not a tiling'
    A={len(cells(R)) for R in P}; assert len(A)==1; return A.pop(),len({shape(R) for R in P})
def poly(R):
    x0,x1,y0,y1,s0,s1=R;p=[(s0-y0,y0),(min(x1,s1-y0),y0),(x1,max(y0,s0-x1)),(x1,s1-x1),(s1-y1,y1),(max(x0,s0-y1),y1),(x0,min(y1,s1-x0)),(x0,s0-x0)]
    q=[]
    for z in p:
        if not q or z!=q[-1]: q.append(z)
    return [(x+y/2,y*3**.5/2) for x,y in q]
def near(r,n,log):
    for l in open(log):
        if l.startswith(('near','PERFECT')) and f' n={n} ' in l:
            return [tuple(int(round(float(v)*n)) for v in b.split(']')[0].split(',')) for b in l.split('[')[1:]]
half=[(2,9,0,6,8,15),(9,13,0,6,9,19),(13,16,0,8,13,24),(0,13,6,8,8,21)]
n=8; eight=half+[(2*n-b,2*n-a,2*n-d,2*n-c,4*n-f,4*n-e) for a,b,c,d,e,f in half]
six=near(6,24,'runs/cforms_n4_r6.log')
if __name__=='__main__':
    C=['#c8402f','#1f3a5f','#e3a72f','#7d9c8c','#d98a7b','#2b2b2b','#5f86b3','#b9a88a']
    fig,ax=plt.subplots(1,2,figsize=(13,6.4),facecolor='#f3ecdd')
    for a,P,n,txt in((ax[0],six,24,'side 24: six pieces of 576'),(ax[1],eight,8,'side 8: eight pieces of 48')):
        A,d=check(P,n);print(n,A,d,P);seen={}
        for R in P:
            k=shape(R);col=seen.setdefault(k,C[len(seen)]);p=poly(R)
            a.fill(*zip(*p),color=col,ec='#f3ecdd',lw=3.5,joinstyle='miter')
        a.set_aspect('equal');a.axis('off');a.set_title(f'{txt}, {d} different shapes',fontfamily='DejaVu Sans',fontsize=13,color='#2b2b2b',y=-.07)
    plt.tight_layout();plt.savefig('near-perfect.png',dpi=130,facecolor=fig.get_facecolor())
