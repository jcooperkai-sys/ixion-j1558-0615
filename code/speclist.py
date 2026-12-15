"""Which listed objects already have a public spectrum? DESI DR1, SDSS, and Roman prism or grism frames."""
import re,sys,json,urllib.request,urllib.parse,collections,concurrent.futures as cf
s=open(sys.argv[1]).read(); P=[]
for l in s.splitlines():
    if not l.startswith('| '): continue
    n=l.split('|')[1].strip()
    for i,(a,b) in enumerate(re.findall(r'(\d+\.\d+) ([+-]?\d+\.\d+)',l.split('|')[2])): P.append((n+(f'#{i+1}' if i else ''),float(a),float(b)))
def viz(t,ra,de,c,r=2.5):
    for h in('vizier.cfa.harvard.edu','vizier.idia.ac.za'):
        try:
            b=urllib.request.urlopen(f'https://{h}/viz-bin/asu-tsv?-source={t}&-c={ra}%20{"%2B" if de>=0 else ""}{de}&-c.rs={r}&-out={c}&-out.max=5',timeout=90).read().decode(errors='replace'); L=[l for l in b.splitlines() if l.strip() and l[0]!='#']
            return [x.replace('\t',' ') for x in L[3:]]
        except Exception: pass
    return ['FAILED']
def roman(ra,de):
    try:
        d=urllib.parse.urlencode(dict(request=json.dumps(dict(service='Mast.Caom.Cone',params=dict(ra=ra,dec=de,radius=.001),format='json',pagesize=5000,page=1)))).encode(); x=json.load(urllib.request.urlopen('https://mast.stsci.edu/api/v0/invoke',d,timeout=200))['data']
        c=collections.Counter((i['obs_collection'],(i['filters'] or '')) for i in x if i['obs_collection'] in('HST','JWST') or (i['obs_collection']=='ROMAN' and (i['filters'] or '') in('PRISM','GRISM'))); return dict(c)
    except Exception as e: return repr(e)[:60]
def one(p): return p,viz('V/161/zcatdr1',p[1],p[2],'RA_ICRS,DE_ICRS,z,e_z,f_z,SpType,ZCAT'),viz('V/154/sdss16',p[1],p[2],'zsp,spCl,subClass'),roman(*p[1:])
print(len(P)); 
with cf.ThreadPoolExecutor(5) as ex:
    for p,a,b,c in ex.map(one,P):
        b=[x for x in b if x.strip()]
        if a or b or c: print(p,'DESI',a,'SDSS',b,'SPACE',{f'{k[0]} {k[1]}':v for k,v in c.items()} if isinstance(c,dict) else c,flush=True)
