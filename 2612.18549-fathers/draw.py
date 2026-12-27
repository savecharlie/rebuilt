"""The picture: of the children still to come, how many arrive this year? By mother's age, and by father's.
Look and settings from ../2612.38923-shower-curtain/draw.py."""
import warnings, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from fathers import *; from countries import read,curves
warnings.filterwarnings('ignore')
def fin(g,cs,lo,hi):
    H={}
    for c in cs:
        r=cohort(g,c,lo,hi)
        if r: [H.setdefault(int(a),[]).append(x) for a,x in zip(r[0],hazard(*r[1:]))]
    A=np.array(sorted(H)); return A,100*(1-np.exp(-np.array([np.median(H[a]) for a in A])))
BG,INK,SOFT,GRID='#fcfcfb','#0b0b0b','#52514e','#e1e0d9'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'text.color':INK})
F,ax=plt.subplots(figsize=(10,6.4),dpi=160,facecolor=BG); ax.set_facecolor(BG)
for c in 'AUS CAN DEUTNP DNK ESP EST HUN ITA POL USA'.split():
    n,A,h=curves(read(f'data/hfc/m_{c}.txt'),15,59,45); k=(A>=24)&(A<=57); ax.plot(A[k],100*(1-np.exp(-h[k])),color='#c4c3bd',lw=1.1,zorder=1)
A,q=fin(gm,range(1955,1972),15,54); k=(A>=20)&(A<=45); ax.plot(A[k],q[k],color='#257de0',lw=3,zorder=3,solid_capstyle='round')
B,p=fin(gf,range(1950,1967),15,59); j=(B>=24)&(B<=57); ax.plot(B[j],p[j],color='#f47230',lw=3,zorder=3,solid_capstyle='round')
ax.set_yscale('log'); ax.set_yticks([2.5,5,10,20,40]); ax.set_yticklabels(['2.5%','5%','10%','20%','40%']); ax.minorticks_off()
ax.set_xlim(19,58.5); ax.set_ylim(2.2,62); ax.set_xticks(range(20,60,5)); ax.grid(axis='y',color=GRID,lw=1); ax.set_axisbelow(True)
for s in('top','right','left'): ax.spines[s].set_visible(False)
ax.spines['bottom'].set_color(GRID); ax.tick_params(length=0,labelcolor=SOFT); ax.set_xlabel("the parent's age",color=SOFT,labelpad=8)
ax.text(40.2,45,"counted by the mother's age",fontsize=14,weight='bold',ha='right'); ax.text(57.4,12.4,"counted by the father's age",fontsize=14,weight='bold',ha='right')
ax.text(57.4,10.75,'thin lines: fathers in ten other countries',color=SOFT,fontsize=11.5,ha='right')
F.text(.03,.952,'Of the children still to come, how many are born this year?',fontsize=17,weight='bold')
F.text(.03,.908,"Finland's births from 1990 to 2025, counted twice. Each line across is double the one below it.",fontsize=12.5,color=SOFT)
F.subplots_adjust(left=.075,right=.975,top=.875,bottom=.105); F.savefig('two-parents.png',facecolor=BG)
print('mothers',dict(zip(A[k].tolist(),q[k].round(0).tolist()))); print('fathers',dict(zip(B[j].tolist(),p[j].round(0).tolist())))
