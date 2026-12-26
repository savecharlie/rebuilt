"""The five nine-piece perfect hexagons that verify.py passed at sides 9,576 and 33,768."""
import sys,io,contextlib
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.argv=['x','runs/fast_n4_r9_sample.log']
with contextlib.redirect_stdout(io.StringIO()): exec(open('verify.py').read())
from draw import poly
C=['#1f3a5f','#c8402f','#e3a72f','#7d9c8c','#2b2b2b','#d98a7b','#5f86b3','#b9a88a','#8c4a5e']
S=sorted((v for v in seen.values() if v[0]>5000),key=lambda t:t[0])
allsh=[]
fig,ax=plt.subplots(1,5,figsize=(20,4.3),facecolor='#f3ecdd')
for a,(n,P) in zip(ax,S):
    P=sorted(P,key=lambda R:shape(R),reverse=True)
    for i,R in enumerate(P):
        a.fill(*zip(*[(x/n,y/n) for x,y in poly(R)]),color=C[i],ec='#f3ecdd',lw=2.2,joinstyle='miter')
    a.set_aspect('equal');a.axis('off');a.set_title(f'side {n:,}',y=-.08,fontsize=13,color='#2b2b2b')
plt.subplots_adjust(.01,.04,.99,1,.03);plt.savefig('nine-pieces.png',dpi=90,facecolor=fig.get_facecolor())
