#!/usr/bin/env python3
"""Eight places, one star. Each sky is true to its minute, all at one scale.
Positions: skyfield + de421. Stars: Yale Bright Star Catalogue (bright.json).
No existing tool draws this: skyfield places the stars, the silhouettes are by hand here."""
import json, math, os
from skyfield.api import load, Star, wgs84
ts=load.timescale(); eph=load('de421.bsp'); E=eph['earth']  # skyfield fetches it the first time
B=json.load(open('bright.json'))
import numpy as np
cat=Star(ra_hours=np.array([s['ra']/15 for s in B]),dec_degrees=np.array([s['dec'] for s in B]))
nova=Star(ra_hours=8+11/60+46.06/3600,dec_degrees=-(35+21/60+5/3600))
W,SKY,GR,K=412,406,66,7.0          # panel width, sky height, ground, px per degree
NX=.66*W
S='#06070c'                         # silhouette
def airmass(a): a=max(a,.3); return 1/(math.sin(math.radians(a))+.50572*(a+6.07995)**-1.6364)
def sky(lat,lon,h,t,mag,k=.2):
    o=(E+wgs84.latlon(lat,lon,elevation_m=h)).at(ts.utc(*t))
    a0,z0,_=o.observe(nova).apparent().altaz(temperature_C=5,pressure_mbar=1012); a0,z0=a0.degrees,z0.degrees
    al,az,_=o.observe(cat).apparent().altaz(temperature_C=5,pressure_mbar=1012); out=[]
    for s,a,z in zip(B,al.degrees,az.degrees):
        if a<.2: continue
        dz=(z-z0+180)%360-180; x=NX+dz*math.cos(math.radians(a))*K; y=SKY-a*K
        m=s['V']+k*(airmass(a)-1)
        if not(4<x<W-4 and 4<y) or m>5: continue
        bv=s['bv'] or 0; c='#cfe0ff' if bv<.1 else '#f3f3ff' if bv<.6 else '#ffeed2' if bv<1.2 else '#ffd3a6'
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{max(.7,3.7-.62*m):.2f}" fill="{c}" opacity="{min(1,1.18-.13*m):.2f}"/>')
    m=mag+k*(airmass(a0)-1); y=SKY-a0*K; r=max(2.3,4.9-.75*m)
    out.append(f'<circle cx="{NX:.1f}" cy="{y:.1f}" r="{r*4.6:.1f}" fill="url(#glow)"/><circle cx="{NX:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="#ffd45e"/>')
    print('%.1f deg up, seen at mag %.1f'%(a0,m)); return ''.join(out)
def L(p,w,c=S): return f'<path d="{p}" fill="none" stroke="{c}" stroke-width="{w}" stroke-linecap="round" stroke-linejoin="round"/>'
def F(p,c=S): return f'<path d="{p}" fill="{c}"/>'
G=SKY
WIN='#c98d3f'; DIM='#4a4031'
def takiyama():   # a one-storey tiled house; a boy with glasses at the small window
    return (F(f'M-5 {G-128} Q60 {G-150} 108 {G-196} Q150 {G-152} 212 {G-122} L206 {G-112} L-5 {G-112}Z')+F(f'M-5 {G-116}H176V{G+4}H-5Z')
     +f'<rect x="98" y="{G-88}" width="52" height="46" fill="{DIM}"/>'
     +F(f'M108 {G-42} Q110 {G-54} 121 {G-55} L121 {G-60} Q111 {G-66} 113 {G-76} Q117 {G-87} 129 {G-84} Q138 {G-81} 137 {G-72} L140 {G-67} L137 {G-65} Q137 {G-57} 130 {G-57} L131 {G-54} Q139 {G-51} 141 {G-42}Z')
     +f'<circle cx="133" cy="{G-71}" r="4" fill="none" stroke="#b9a988" stroke-width="1.3"/><path d="M129 {G-71}L119 {G-72}" stroke="#b9a988" stroke-width="1.1"/>'
     +f'<rect x="98" y="{G-88}" width="52" height="46" fill="none" stroke="{S}" stroke-width="5"/>')
def boyden():     # two cameras on one mount, a slatted hut, and nobody
    return (F(f'M10 {G+4}V{G-58}L58 {G-80}L106 {G-58}V{G+4}Z')+L(f'M150 {G+2}L160 {G-52}L172 {G+2}',8)+L(f'M160 {G-52}L166 {G-70}',10)
     +L(f'M146 {G-54}L184 {G-100}',21)+L(f'M172 {G-40}L203 {G-77}',15)+L(f'M181 {G-97}L189 {G-107}',26)+L(f'M201 {G-75}L207 {G-82}',19)+L(f'M158 {G-68}L184 {G-52}',7))
def dawson():     # on his own flat roof, head back, hands in his coat
    t=G-104
    return (F(f'M-5 {t}H178V{G+4}H-5Z')+F(f'M-5 {t-14}H186V{t+4}H-5Z')+f'<rect x="28" y="{t+34}" width="30" height="42" fill="#12151f"/><rect x="104" y="{t+34}" width="30" height="42" fill="#12151f"/>'
     +F(f'M92 {t-12}L95 {t-66}Q96 {t-82} 110 {t-83}Q124 {t-82} 125 {t-66}L130 {t-12}Z')+L(f'M122 {t-74}L133 {t-54}L122 {t-42}',8)+L(f'M98 {t-74}L90 {t-54}L99 {t-42}',8)
     +L(f'M110 {t-82}L112 {t-90}',8)+f'<ellipse cx="114" cy="{t-98}" rx="10" ry="11.5" transform="rotate(24 114 {t-98})" fill="{S}"/>'+F(f'M121 {t-104}L126.5 {t-101}L122 {t-97}Z'))
def sofue():      # upstairs, the lamp still on, a sock on her left hand and the needle in her right
    y=G-150
    return (F(f'M-5 {G-196}Q50 {G-214} 96 {G-246}Q142 {G-214} 194 {G-196}L190 {G-187}H-5Z')+F(f'M-5 {G-190}H172V{G-82}H-5Z')+F(f'M-5 {G-96}L212 {G-84}L206 {G-72}H-5Z')+F(f'M-5 {G-80}H186V{G+4}H-5Z')
     +f'<rect x="56" y="{y-24}" width="100" height="62" fill="{WIN}"/><circle cx="76" cy="{y-10}" r="7" fill="#ffe2a0"/><path d="M76 {y-24}V{y-16}" stroke="{S}" stroke-width="1.5"/>'
     +F(f'M84 {y+38}Q86 {y+18} 98 {y+14}L99 {y+9}Q90 {y+8} 89 {y+14}Q86 {y-2} 92 {y-9}Q101 {y-17} 111 {y-10}Q116 {y-5} 114 {y+1}L117 {y+4}L113 {y+6}Q112 {y+12} 107 {y+12}L107 {y+15}Q117 {y+18} 119 {y+38}Z')
     +L(f'M112 {y+22}L123 {y+31}L132 {y+22}',6)+L(f'M133 {y+22}L133 {y+12}Q134 {y+7} 141 {y+8}',7)+f'<path d="M128 {y+27}Q140 {y+30} 146 {y+16}" stroke="#ffe9bd" stroke-width="1.1" fill="none"/>'
     +f'<rect x="56" y="{y-24}" width="100" height="62" fill="none" stroke="{S}" stroke-width="4"/>')
def kuroiwa():    # one very small window in a very long wall
    return (F(f'M-5 {G-104}L190 {G-104}L206 {G-76}H-5Z')+F(f'M-5 {G-80}H194V{G+4}H-5Z')+''.join(f'<rect x="{x}" y="{G-58}" width="26" height="30" fill="#10131c"/>' for x in(8,52,96))
     +f'<rect x="150" y="{G-66}" width="27" height="24" fill="{DIM}"/>'+F(f'M154 {G-42}Q155 {G-47} 161 {G-48}Q154 {G-54} 157 {G-59}Q162 {G-65} 168 {G-61}Q172 {G-58} 170 {G-54}L172 {G-52}L170 {G-50}Q169 {G-47} 166 {G-48}Q173 {G-47} 174 {G-42}Z')
     +f'<rect x="150" y="{G-66}" width="27" height="24" fill="none" stroke="{S}" stroke-width="3"/>')
def kanamori():   # stopped in the middle of a sweep
    x=104
    return (F(f'M-5 {G+4}V{G-30}L40 {G-52}L86 {G-34}L130 {G-58}L188 {G-26}L240 {G-38}L300 {G-20}L360 {G-36}L{W+5} {G-24}V{G+4}Z','#0a0d17')
     +L(f'M{x-6} {G-44}L{x-13} {G+16}',12)+L(f'M{x+7} {G-44}L{x+15} {G+16}',12)+F(f'M{x-16} {G-40}L{x-13} {G-92}Q{x} {G-102} {x+14} {G-92}L{x+17} {G-40}Z')
     +L(f'M{x+10} {G-88}L{x+30} {G-68}L{x+41} {G-78}',8)+L(f'M{x-9} {G-88}L{x+4} {G-62}L{x+34} {G-54}',8)+L(f'M{x+1} {G-96}L{x+3} {G-105}',8)
     +f'<ellipse cx="{x+5}" cy="{G-113}" rx="10" ry="11.5" transform="rotate(16 {x+5} {G-113})" fill="{S}"/>'+F(f'M{x+13} {G-117}L{x+17.5} {G-113}L{x+13} {G-109}Z')
     +L(f'M{x+44} {G-96}L{x+28} {G-8}',3.4)+F(f'M{x+26} {G-12}L{x+33} {G-11}L{x+44} {G+24}L{x+8} {G+22}Z')+''.join(L(f'M{x+a} {G+b}l5 -2',3,'#05060a') for a,b in((58,22),(66,17),(74,23),(82,19),(70,26),(90,24))))
def nakahara():   # the small one is still asleep on his feet
    x=150
    return (F(f'M-5 {G-168}L82 {G-150}L78 {G-142}H72V{G+4}H-5Z')+f'<rect x="18" y="{G-112}" width="38" height="{114}" fill="{DIM}"/>'
     +L(f'M{x-6} {G-44}L{x-8} {G+18}',12)+L(f'M{x+8} {G-44}L{x+11} {G+18}',12)+F(f'M{x-17} {G-28}L{x-13} {G-92}Q{x} {G-102} {x+14} {G-92}L{x+18} {G-28}Z')+L(f'M{x+1} {G-96}L{x+4} {G-105}',8)
     +f'<ellipse cx="{x+6}" cy="{G-113}" rx="10" ry="11.5" transform="rotate(20 {x+6} {G-113})" fill="{S}"/>'+F(f'M{x+14} {G-117}L{x+18.5} {G-113.5}L{x+14} {G-109}Z')
     +L(f'M{x-10} {G-88}L{x-20} {G-62}L{x-27} {G-38}',8)+L(f'M{x-27} {G-38}L{x-34} {G-22}',6)
     +F(f'M{x-52} {G+8}L{x-48} {G-24}Q{x-41} {G-32} {x-34} {G-24}L{x-30} {G+8}Z')+L(f'M{x-46} {G+4}V{G+19}',7)+L(f'M{x-36} {G+4}V{G+19}',7)+f'<circle cx="{x-38}" cy="{G-35}" r="9.5" fill="{S}"/>')
def ellis():      # the tube is almost level
    x=96
    return (F(f'M-5 {G+4}V{G-9}Q60 {G-14} 120 {G-6}T250 {G-2}Q330 {G-1} {W+5} {G-5}V{G+4}Z','#0a0d17')
     +L(f'M150 {G-52}L132 {G+22}',4.5)+L(f'M150 {G-52}L152 {G+26}',4.5)+L(f'M150 {G-52}L172 {G+20}',4.5)+L(f'M112 {G-57}L196 {G-60}',11)+L(f'M190 {G-59.8}L204 {G-60.4}',17)+L(f'M116 {G-67}L142 {G-68}',4.5)+L(f'M103 {G-55}L112 {G-56}',6)
     +L(f'M{x-22} {G-30}L{x-12} {G-6}L{x-18} {G+22}',12)+L(f'M{x-28} {G-30}L{x-32} {G-4}L{x-40} {G+21}',12)+L(f'M{x-25} {G-36}L{x-13} {G-62}',24)+L(f'M{x-10} {G-66}L{x+2} {G-44}L{x+18} {G-50}',7.5)
     +L(f'M{x-8} {G-68}L{x-2} {G-70}',9)+f'<ellipse cx="{x+1}" cy="{G-69}" rx="11" ry="10" fill="{S}"/>')
P=[('Tokyo, a toilet window','the 9th by my count, about 4 AM',35.73,139.71,20,(1942,11,8,19,0),1.3,.2,takiyama),
('Bloemfontein, two cameras','the 9th, from 3 AM. Nobody notices',-29.04,26.40,1387,(1942,11,9,0,5),1.2,.15,boyden),
('La Plata, his own roof','the 8th, 11:30 PM',-34.91,-57.93,15,(1942,11,9,2,30),1.1,.2,dawson),
('Tokyo, darning socks','the 11th, 3 AM',35.58,139.73,10,(1942,11,10,18,0),.5,.2,sofue),
('Onoe, the barracks lavatory','the 11th, 4:40 AM',34.74,134.83,5,(1942,11,10,19,40),.5,.2,kuroiwa),
('Matsumoto, sweeping','the 11th, about 5 AM',36.24,137.97,700,(1942,11,10,20,0),.5,.17,kanamori),
('Nagasaki, a child to the toilet','the 11th, 5:12 AM',32.75,129.87,30,(1942,11,10,20,12),.5,.2,nakahara),
('North Wales, before fishing','the 13th, 4:25 AM',53.2876,-3.8052,122,(1942,11,13,4,25),.7,.12,ellis)]
RH=SKY+GR+88; out=[]
for i,(a,b,la,lo,h,t,m,k,f) in enumerate(P):
    X=8+(i%2)*(W+20); Y=8+(i//2)*RH; print(a,end=': ')
    out.append(f'<g transform="translate({X} {Y})"><g clip-path="url(#c)"><rect width="{W}" height="{SKY+GR}" fill="url(#n)"/>{sky(la,lo,h,t,m,k)}{f()}<rect y="{G+2}" width="{W}" height="{GR}" fill="{S}" opacity=".0"/>'
      +f'<path d="M0 {G+2}H{W}V{SKY+GR}H0Z" fill="{S}" style="mix-blend-mode:normal" opacity="{0 if f in(kanamori,nakahara,ellis) else 1}"/>'
      +f'</g><text class="t" x="2" y="{SKY+GR+30}" font-size="25">{a}</text><text class="s" x="2" y="{SKY+GR+57}" font-size="21">{b}</text></g>')
    if f in (kanamori,nakahara,ellis):   # ground goes UNDER the figures, a shade lighter so their feet show
        out[-1]=out[-1].replace(f()+'<rect',f'<rect y="{G}" width="{W}" height="{GR}" fill="#111624"/>'+f()+'<rect')
H=8+4*RH
open('eight-windows.svg','w').write(f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W*2+36} {H}" font-family="Georgia, serif" role="img" aria-label="Eight small night scenes, each with the same gold star at its true height above that horizon.">
<style>.t{{fill:#191919}}.s{{fill:#666}}@media(prefers-color-scheme:dark){{.t{{fill:#efefef}}.s{{fill:#9c9c9c}}}}</style>
<defs><linearGradient id="n" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#0d1430"/><stop offset=".6" stop-color="#1a2548"/><stop offset=".86" stop-color="#2b3a60"/><stop offset="1" stop-color="#2b3a60"/></linearGradient>
<radialGradient id="glow"><stop offset="0" stop-color="#ffd45e" stop-opacity=".6"/><stop offset="1" stop-color="#ffd45e" stop-opacity="0"/></radialGradient><clipPath id="c"><rect width="{W}" height="{SKY+GR}" rx="3"/></clipPath></defs>
{"".join(out)}</svg>''')
