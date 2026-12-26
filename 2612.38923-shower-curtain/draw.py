"""Two panels: the free curtain as the water cools (model), and grams at the hem against grams of cloth (model, with the paper's 3D runs)."""
import numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from scipy.optimize import brentq
from curtain import shower,shape
BG,INK,SOFT,GRID='#fcfcfb','#0b0b0b','#52514e','#e1e0d9';BLUE,RED,ORANGE='#2a78d6','#e34948','#eb6834'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':INK,'axes.labelcolor':SOFT,'xtick.color':SOFT,'ytick.color':SOFT,'axes.edgecolor':GRID})
f,(a,b)=plt.subplots(1,2,figsize=(13,7),facecolor=BG,gridspec_kw=dict(width_ratios=[1,1.15],wspace=.24));f.subplots_adjust(left=.06,right=.97,top=.88,bottom=.1)
cm=matplotlib.colors.LinearSegmentedColormap.from_list('d',[BLUE,'#b9b8b2',RED])
for T in(5,10,17.2,25,32,40):
    z,d=shape(shower(T,9,True));turn=T==17.2
    a.plot(d*100,z+.08,color=INK if turn else cm(np.clip((T-17.2)/45+.5,0,1)),lw=3 if turn else 2,zorder=4 if turn else 3)
    a.text(d[0]*100,.035,f'{T:g}°',ha='center',va='top',weight='bold' if turn else 'normal',zorder=5,bbox=dict(fc=BG,ec='none',pad=1))
a.axvline(0,color=GRID,lw=1.2,zorder=1);a.plot([-6,6],[2,2],color=SOFT,lw=5,solid_capstyle='round');a.text(0,2.05,'rod',ha='center',color=SOFT)
a.set(xlim=(-34,54),ylim=(-.12,2.15),xlabel='sideways, cm      (← out into the room        in toward you →)',ylabel='height, m')
a.set_title('A loose curtain as the water cools',loc='left',fontsize=14,pad=26)
a.text(0,1.015,'Simple model. Water in °C, room at 25°. At 17.2° the hem hangs under the rod.',transform=a.transAxes,color=SOFT,fontsize=10)
g=np.linspace(0,520,60);big=lambda r,m:100*max(shape(shower(40),r,m)[1])
for lab,c,F,dy in(('weight along the hem',BLUE,lambda x:big(.1,.02+x/1000),1.7),('the same weight as thicker cloth',ORANGE,lambda x:big(.1+x/2000,.02),13.2)):
    b.plot(g,[F(x) for x in g],color=c,lw=2);b.text(516,dy,lab,ha='right',va='center')
for x,y,c in((0,25.3,SOFT),(130,8.7,BLUE),(280,5.0,BLUE),(240,14.4,ORANGE),(500,10.2,ORANGE)):b.plot(x,y,'o',ms=9,mfc=c,mec=BG,mew=2,zorder=5)
b.plot(300,25.4,'o',ms=9,mfc=SOFT,mec=BG,mew=2);b.text(318,25.4,"the paper's 3D runs",va='center',color=SOFT)
b.plot([290,310],[23.8,23.8],color=SOFT,lw=2);b.text(318,23.8,'the simple model',va='center',color=SOFT)
b.set(xlim=(-12,525),ylim=(0,28),xlabel='grams added per metre of curtain width',ylabel='how far the curtain moves in, cm');b.grid(axis='y',color=GRID,lw=.8);b.set_axisbelow(True)
b.set_title('Where to put the weight',loc='left',fontsize=14,pad=26);b.text(0,1.015,'Hot shower: 40° water, 9 litres a minute, bottom edge tucked in place.',transform=b.transAxes,color=SOFT,fontsize=10)
for x in(a,b):
    x.set_facecolor(BG);x.tick_params(length=0)
    for k in('top','right'):x.spines[k].set_visible(False)
f.savefig('curtain.png',dpi=110,facecolor=BG)
print('hem grams that equal +500 g/m of cloth: %.0f'%(1000*(brentq(lambda m:big(.1,m)-big(.35,.02),.02,1)-.02)))
