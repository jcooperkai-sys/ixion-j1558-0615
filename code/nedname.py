"""NED by name when its position search is down: every plausible survey name within a few tenths of an arcsecond."""
import json,urllib.request,urllib.parse,time
def q(n):
    for _ in range(3):
        try: return json.load(urllib.request.urlopen('https://ned.ipac.caltech.edu/srs/ObjectLookup',urllib.parse.urlencode(dict(json=json.dumps(dict(name=dict(v=n))))).encode(),timeout=60))
        except Exception as e: err=e; time.sleep(2)
    return dict(ResultCode=-1,Message=repr(err))
for n in('SDSS J155817.94+061502.2',): r=q(n); print(n,r['ResultCode'],r.get('Preferred',{}).get('Name'))
L=[f'{p} J155817.{a:02d}+061502.{b}' for p in('SDSS','WISEA') for a in range(89,98) for b in range(0,5)]+['WISE J155817.92+061502.1','DESI J239.5748+06.2506','DESI J239.5747+06.2506','GALEXASC J155817.94+061502.2']
c={}
for n in L:
    r=q(n); c[r['ResultCode']]=c.get(r['ResultCode'],0)+1
    if r['ResultCode']==3: print('HIT',n,json.dumps(r.get('Preferred')))
    time.sleep(.3)
print(len(L),'names',c)
