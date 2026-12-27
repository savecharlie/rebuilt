"""The risk of being born, counted by mother's age and by father's. Finland, cohorts of parents, 1990-2025."""
import json, numpy as np
def load(f):
    d=json.load(open('data/'+f)); a=np.array([np.nan if v is None else v for v in d['value']],float).reshape(d['size'])
    lab=[]
    for k in d['id']:
        c=d['dimension'][k]['category']; ix=c['index']
        ks=sorted(ix,key=ix.get) if isinstance(ix,dict) else ix
        lab.append([c['label'][x] for x in ks])
    return a,lab
F,fl=load('14mp.json'); M,ml=load('12dm.json'); P,pl=load('11rd.json')
F=F[...,0,0]                       # year, order, father's age
M=np.moveaxis(M[:,:,0,:,0],1,2)    # year, order, mother's age
Y=[int(y) for y in fl[0]]; assert Y==[int(y) for y in ml[0]]==list(range(1990,2026))
PY=[int(y) for y in pl[0]]
def grid(A,labs,order='Total',lo=15,hi=59,orders=None):
    """births[year][age lo..hi, last column = hi+1 and over]"""
    io=orders.index(order); g=np.zeros((len(Y),hi-lo+2))
    for a in range(lo,hi+1): g[:,a-lo]=A[:,io,labs.index(str(a))]
    top=[l for l in labs if l.endswith('-') and not l.startswith('0')][0]
    g[:,-1]=A[:,io,labs.index(top)]
    return np.nan_to_num(g)
def pop(sex,age):
    s=pl[1].index(sex); a=pl[2].index(str(age)); e={y:P[i,s,a,0] for i,y in enumerate(PY)}
    return {y:(e[y]+e[y-1])/2 for y in range(1973,2026)}
def cohort(g,c,lo,hi,sex=None):
    """births of the cohort born in year c at each age, first observed age to hi, plus the lump above hi"""
    a0=max(lo,1990-c); ages=np.arange(a0,hi+1)
    if c+hi>2025: return None
    b=np.array([g[c+a-1990,a-lo] for a in ages])
    if sex: b=b/np.array([pop(sex,a)[c+a] for a in ages])
    y=min(c+hi+2,2025); tail=g[y-1990,-1]
    if sex: tail=tail/pop(sex,hi+1)[y]
    return ages,b,tail
def hazard(b,tail):
    left=np.cumsum(b[::-1])[::-1]+tail
    return -np.log(1-b/left)
def slope(ages,h,a,b,w=None):
    k=(ages>=a)&(ages<=b)&np.isfinite(h)&(h>0)
    if k.sum()<b-a+1: return np.nan
    return np.polyfit(ages[k],np.log(h[k]),1,w=None if w is None else np.sqrt(w[k]))[0]
MO=dict(lo=15,hi=54); FA=dict(lo=15,hi=59)
gm=grid(M,ml[1],orders=ml[3],**MO); gf=grid(F,fl[2],orders=fl[1],**FA)
if __name__=='__main__':
    unk=F[:,0,fl[2].index('Unknown')]; print('fathers of unknown age, share by year',np.round(unk/F[:,0,0],3)[[0,10,20,30,35]])
    print('totals agree:',np.nansum(F[:,0,0]),np.nansum(M[:,0,0]),' 60+ per year',gf[:,-1].astype(int).tolist(),' mothers 55+',gm[:,-1].astype(int).tolist())
    for name,g,lo,hi,sex,cs in(('mothers',gm,15,54,'Females',range(1955,1972)),('fathers',gf,15,59,'Males',range(1950,1967))):
        for use in(None,sex):
            H={}
            for c in cs:
                r=cohort(g,c,lo,hi,use)
                if r is None: continue
                for a,x in zip(r[0],hazard(*r[1:])): H.setdefault(int(a),[]).append(x)
            print(name,'counts' if use is None else 'rates')
            print('  '+' '.join(f'{a}:{np.median(H[a]):.3f}' for a in sorted(H)))
            for r in((25,35),(35,45),(45,50),(45,55),(45,59)):
                s=[slope(x[0],hazard(*x[1:]),*r) for c in cs if (x:=cohort(g,c,lo,hi,use))]
                s=[v for v in s if np.isfinite(v)]
                if s and r[1]<=hi: print(f'   slope {r}: median {np.median(s):.3f}  range {min(s):.3f}..{max(s):.3f}  n={len(s)}')
