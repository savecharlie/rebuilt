import json, urllib.request, os
UA={'User-Agent':'research-reader/1.0','Content-Type':'application/json'}
B='https://pxdata.stat.fi/PXWeb/api/v1/en/StatFin/'
from concurrent.futures import ThreadPoolExecutor
os.makedirs('data',exist_ok=True)
def meta(p): return json.load(urllib.request.urlopen(urllib.request.Request(B+p,headers=UA),timeout=30))
def get(p,pick):
    m=meta(p); q=[]
    for v in m['variables']:
        want=pick.get(v['text'])
        vals=v['values'] if want is None else [c for c,t in zip(v['values'],v['valueTexts']) if t in want]
        assert vals,(p,v['text'],v['valueTexts'][:9])
        q.append({'code':v['code'],'selection':{'filter':'item','values':vals}})
    body=json.dumps({'query':q,'response':{'format':'json-stat2'}}).encode()
    d=json.load(urllib.request.urlopen(urllib.request.Request(B+p,data=body,headers=UA),timeout=50))
    f='data/'+os.path.basename(p)[:-3]+'.json'; json.dump(d,open(f,'w')); return f,d['id'],d['size'],d.get('updated')
jobs=[('synt/14mp.px',{'Sex':['Total']}),('synt/12dm.px',{'Sex':['Total']}),('vaerak/11rd.px',{})]
if __name__=='__main__':
    print([ (v['text'],len(v['values']),v['valueTexts'][:4]) for v in meta('vaerak/11rd.px')['variables']])
    with ThreadPoolExecutor(3) as ex:
        for r in ex.map(lambda j:get(*j),jobs): print(r)
HFC='AUS CAN DEUTE DEUTNP DEUTW DNK ESP EST FIN FRA GBRTENW HUN ITA JPN POL PRT SWE TWN USA'.split()
def hfc(c):
    os.makedirs('data/hfc',exist_ok=True); b='https://www.fertilitydata.org/File/GetFile/Country/'
    for u,f in((f'{b}males%5C{c}%5Cm_{c}_ASFRstand_TOT.txt','m_'),(f'{b}{c}%5C{c}_ASFRstand_TOT.txt','f_')):
        open(f'data/hfc/{f}{c}.txt','wb').write(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':UA['User-Agent']}),timeout=40).read())
    return c
if __name__=='__main__':
    print(get('kuol/12ap.px',{}))
    with ThreadPoolExecutor(4) as ex: print(list(ex.map(hfc,HFC)))
