"""How bright was the nova on Harvard's plates? Compare its halo with those of catalogued stars on the same glass.
Needs numpy, scipy, astropy, curl. Cutouts come from DASCH's public API and are kept in cut/.
Usage: python3 plates.py"""
import base64,gzip,io,json,math,os,subprocess,concurrent.futures as cf
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter
URL='https://api.starglass.cfa.harvard.edu/public/dasch/dr7/cutout'
NOVA=(122.94193,-35.35139)
C={'rb11888':(120.417,-44.383,'9 Nov 00:04-02:04 UT'),'am22852':(135.713,-34.094,'9 Nov 00:09-01:39 UT'),'am22857':(120.280,-18.526,'9-10 Nov 23:38-01:08 UT')}
# left out: gamma1 Vel sits in gamma2's blot; tau CMa and the B 3.44 star on am22852 run together with others; alpha Pyx is half off one plate
SKIP={'Gam1Vel','30Tau CMa','Alp Pyx'}
def cut(p,ra,dec):
    os.makedirs('cut',exist_ok=True); f=f'cut/{p}_{ra:.3f}_{dec:.3f}.json'
    if not os.path.exists(f):
        subprocess.run(['curl','-s','-m','60','-X','POST',URL,'-H','Content-Type: application/json','-d',json.dumps(dict(plate_id=p,solution_number=0,center_ra_deg=ra,center_dec_deg=dec)),'-o',f],check=True)
    if os.path.getsize(f)<1000: return None      # off the edge of the glass
    return fits.open(io.BytesIO(gzip.decompress(base64.b64decode(json.load(open(f))))))[0].data.astype(float)
def halo(d,a=4.4,b=5.6):
    """median darkness 4.4 to 5.6 arcmin from the middle of the blot, above the background. Nearer in, the emulsion is burnt out."""
    s=gaussian_filter(np.nan_to_num(d,nan=np.nanmedian(d)),25)[250:585,250:585]; j,i=np.unravel_index(s.argmax(),s.shape)
    y,x=np.mgrid[:d.shape[0],:d.shape[1]]; r=np.hypot(x-i-250,y-j-250)*1.44/60
    return np.nanmedian(d[(r>a)&(r<b)])-np.nanpercentile(d[r>8.5],30)
def sep(a,b,c,d):
    a,b,c,d=map(math.radians,(a,b,c,d)); return math.degrees(math.acos(min(1,math.sin(b)*math.sin(d)+math.cos(b)*math.cos(d)*math.cos(a-c))))
def run(p):
    ra,dec,_=C[p]; T=[s for s in json.load(open('bright.json')) if s['bv'] is not None and s['bv']<.5 and s['V']+s['bv']<4.3 and sep(s['ra'],s['dec'],ra,dec)<19 and s['n'] not in SKIP and not(p=='am22852' and abs(s['V']+s['bv']-3.44)<.01)]
    with cf.ThreadPoolExecutor(5) as ex: D=list(ex.map(lambda s:cut(p,s['ra'],s['dec']),T))
    P=[(np.log10(h),s['V']+s['bv'],s['n']) for s,d in zip(T,D) if d is not None and (h:=halo(d))>60]
    x=np.array([q[0] for q in P]); y=np.array([q[1] for q in P]); n=np.log10(halo(cut(p,*NOVA))); fit=lambda x,y,v:np.polyval(np.polyfit(x,y,1),v)
    loo=np.array([y[i]-fit(np.delete(x,i),np.delete(y,i),x[i]) for i in range(len(x))])
    return fit(x,y,n),np.sqrt((loo**2).mean()),sorted(P,key=lambda q:-q[0]),n
if __name__=='__main__':
    for p in C:
        m,e,P,n=run(p); print(f'{p} ({C[p][2]}): nova B = {m:.2f}; each star guessed from the others misses by {e:.2f} rms, {len(P)} stars')
        print('   darkest halos:',', '.join(f'{(q[2] or "unnamed")} B {q[1]:.2f}' for q in P[:3]),'| nova darker than all of them' if n>P[0][0] else '')
