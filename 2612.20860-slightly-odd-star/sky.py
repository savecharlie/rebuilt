"""Where the nova stood for each person, and where Orion and the Dog were when Takiyama looked. Needs skyfield."""
from skyfield.api import load,Star,wgs84
ts=load.timescale(); E=load('de421.bsp')['earth']; eph=load('de421.bsp')
S={'nova':Star(ra_hours=(8,11,46.06),dec_degrees=(-35,21,5)),'zeta Pup':Star(ra_hours=(8,3,35.05),dec_degrees=(-40,0,11.3)),
   'Sirius':Star(ra_hours=(6,45,8.9),dec_degrees=(-16,42,58)),'Betelgeuse':Star(ra_hours=(5,55,10.3),dec_degrees=(7,24,25)),'Sun':eph['sun'],'Moon':eph['moon']}
P=[('Takiyama, 3:00 on the 8th',35.73,139.71,(1942,11,7,18)),('Takiyama, 4:00 on the 8th',35.73,139.71,(1942,11,7,19)),
('Takiyama, 3:00 on the 9th',35.73,139.71,(1942,11,8,18)),('Takiyama, 4:00 on the 9th',35.73,139.71,(1942,11,8,19)),
('Bloemfontein, shutters open',-29.04,26.40,(1942,11,9,0,5)),('Bloemfontein, last one shut',-29.04,26.40,(1942,11,9,2,4)),
('Dawson, 23:30 on the 8th',-34.91,-57.93,(1942,11,9,2,30)),('Sofue, 3:00 on the 11th',35.58,139.73,(1942,11,10,18)),
('Kuroiwa, 4:40',34.74,134.83,(1942,11,10,19,40)),('Kanamori, about 5:00',36.24,137.97,(1942,11,10,20)),('Nakahara, 5:12',32.75,129.87,(1942,11,10,20,12)),
('Ellis, 4:25 on the 13th',53.2876,-3.8052,(1942,11,13,4,25))]
def table():
    out={}
    for n,la,lo,t in P:
        o=(E+wgs84.latlon(la,lo)).at(ts.utc(*t)); out[n]={k:tuple(v.degrees for v in o.observe(s).apparent().altaz(temperature_C=5,pressure_mbar=1012)[:2]) for k,s in S.items()}
    return out
if __name__=='__main__':
    print('height/bearing in degrees'); 
    for n,r in table().items(): print(f'{n:<30}','  '.join(f'{k} {a:.1f}/{z:.0f}' for k,(a,z) in r.items()))
    o=(E+wgs84.latlon(53.2876,-3.8052)).at(ts.utc(1942,11,13,4,25)); print('Ellis with no refraction: %.2f (the paper has about 1.25)'%o.observe(S['nova']).apparent().altaz()[0].degrees)
