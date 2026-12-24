"""Three flames at the published 'flickering death' setting (K=5, t1=3.37, t2=2.28), drawn as light.
Left to right is time, 0 to 620. Brightness is the model's own oscillation, nothing added but colour and the bands' soft edges."""
import numpy as np
from PIL import Image
from flames import *
Z=simulate(5,3.37,2.28,T=620,keep=620,seed=2)[:,0,:]                 # one run, 62000 steps, 3 flames
Wd,Hb=3720,300; x=(np.arange(Wd)*len(Z)/Wd).astype(int); b=[]
for j in (0,1,2):
    r=np.abs(Z[x,j]); s=Z[x,j].real; lum=np.clip(r*1.05*(.62+.38*s/np.maximum(r,1e-9)),0,1)**.62
    y=np.linspace(-1,1,Hb)[:,None]; w=.30+.55*np.clip(r,0,1)[None]**.5
    b.append(np.clip(lum[None]*np.exp(-(np.abs(y)/w)**3.2),0,1)); b.append(np.zeros((36,Wd)))
v=np.vstack([np.zeros((70,Wd))]+b+[np.zeros((34,Wd))])
stops=np.array([0,.12,.35,.6,.82,1]); cols=np.array([[11,9,14],[46,14,16],[150,46,14],[232,120,28],[252,196,92],[255,242,206]])
Image.fromarray(np.stack([np.interp(v,stops,cols[:,k]) for k in range(3)],-1).astype('uint8')).resize((1860,v.shape[0]//2),Image.LANCZOS).save('relight.png')
r=np.abs(Z).max(1); print('dimmest: %.4f at t=%.0f'%(r[2000:].min(),2000*.01+r[2000:].argmin()*.01),'; back above 0.1 for good at t=%.0f'%((np.where(r<.1)[0].max())*.01))
