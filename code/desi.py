"""Every DESI DR1 spectrum inside a Roman picture cell."""
import pandas as pd,numpy as np,concurrent.futures as cf; from dl import dl
g=pd.read_parquet('reg.pq'); g=g[g.cdec>-25].copy(); g['a']=np.floor(g.cra).astype(int); g['b']=np.floor(g.cdec).astype(int); T=g.groupby(['a','b']).agg(r0=('cra','min'),r1=('cra','max'),d0=('cdec','min'),d1=('cdec','max')).reset_index(); print('tiles',len(T))
def one(t):
    p=.04/np.cos(np.radians(t.d1)); 
    try: return dl(f"select targetid,mean_fiber_ra,mean_fiber_dec,z,zerr,zwarn,spectype,subtype,survey,program,chi2,deltachi2 from desi_dr1.zpix where mean_fiber_ra between {t.r0-p} and {t.r1+p} and mean_fiber_dec between {t.d0-.04} and {t.d1+.04}")
    except Exception as e: return (t.a,t.b,str(e)[:100])
with cf.ThreadPoolExecutor(5) as ex: R=list(ex.map(one,[t for _,t in T.iterrows()]))
bad=[r for r in R if isinstance(r,tuple)]; print('failed tiles',len(bad),bad[:2]); d=pd.concat([r for r in R if not isinstance(r,tuple) and len(r)]).drop_duplicates(); print(len(d),d.spectype.value_counts().to_dict())
from astropy.coordinates import SkyCoord; import astropy.units as u
k=d.groupby('targetid').ngroups; c=SkyCoord(d.mean_fiber_ra.values*u.deg,d.mean_fiber_dec.values*u.deg); G=SkyCoord(g.cra.values*u.deg,g.cdec.values*u.deg); i,s,_=c.match_to_catalog_sky(G); d['sep']=s.arcmin; d=d[d.sep<3.4]; print('targets near a Roman cell',d.targetid.nunique(),d.drop_duplicates('targetid').spectype.value_counts().to_dict()); d.to_parquet('desi.pq')
