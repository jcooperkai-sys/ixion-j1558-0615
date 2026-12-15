"""Public CFHT and Subaru exposures of the quasar, one brightness per exposure against Legacy stars in the same cutout."""
import subprocess,io,os,pandas as pd,numpy as np,glob; from astropy.io import fits; from astropy.wcs import WCS
def curl(u,*a): return subprocess.run(['curl','-sL','-m','170','-G',u,*a],capture_output=True).stdout
def tap(q): return pd.read_csv(io.StringIO(curl('https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync',*sum([['--data-urlencode',x] for x in('REQUEST=doQuery','LANG=ADQL','FORMAT=csv','QUERY='+q)],[])).decode()))
R,D=239.574758,6.250624
t=tap(f"select o.collection,o.observationID,p.productID,p.calibrationLevel,p.energy_bandpassName as f,p.time_bounds_lower as mjd,p.time_exposure as ex,p.dataRelease,a.uri,a.contentType from caom2.Plane p join caom2.Observation o on p.obsID=o.obsID join caom2.Artifact a on a.planeID=p.planeID where intersects(p.position_bounds,circle('ICRS',{R},{D},0.001))=1 and o.collection in ('CFHT','CFHTMEGAPIPE','SUBARU') and p.dataRelease<'2026-12-01' and a.productType='science'")
t.to_csv('gd/cfht.csv',index=False); print(len(t)); print(t.groupby(['collection','calibrationLevel','f',t.mjd.round(0)]).size().to_string())
from concurrent.futures import ThreadPoolExecutor
L=pd.read_csv('gd/widels.csv'); c0=np.cos(np.radians(D)); near=pd.read_csv('gd/cal_ls.csv'); near=near[(near.flux_g>0)&(near.fracflux_r<.1)]
u=t[(t.collection=='CFHTMEGAPIPE')&t.uri.str.contains('fits')].drop_duplicates('uri')
def get(r):
    p=f'gd/cfht/mp_{r.observationID}_{r.Index}.fits'
    if not os.path.exists(p) or os.path.getsize(p)<1e5: open(p,'wb').write(curl('https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync','--data-urlencode','ID='+r.uri,'--data-urlencode',f'CIRCLE={R} {D} 0.05'))
    return r,p
rows=[]
for r,p in ThreadPoolExecutor(3).map(get,list(u.itertuples())):
    try: H=fits.open(p,ignore_missing_simple=True)
    except Exception as e: print('bad',p,e); continue
    b=r.f[0]; fb={'g':'flux_g','r':'flux_r','i':'flux_i'}[b]; Z=[]; q=None
    for h in H:
        if h.data is None or h.data.ndim!=2: continue
        I=h.data.astype(float); W=WCS(h.header); sc=.187
        def ap(ra,de,rec=True):
            x,y=map(float,W.all_world2pix(ra,de,0)); n=25
            if not(n<x<I.shape[1]-n and n<y<I.shape[0]-n): return None
            X,Y=int(round(x)),int(round(y)); k=I[Y-n:Y+n+1,X-n:X+n+1]; G=np.mgrid[-n:n+1,-n:n+1]; dy,dx=G[0]-(y-Y),G[1]-(x-X); rr=np.hypot(dy,dx); a=(rr>14)&(rr<24); bg=np.median(k[a]); s=1.48*np.median(abs(k[a]-bg))
            if rec: 
                w=np.clip(k-bg,0,None)*(rr<5); 
                if w.sum()>0 and k[rr<5].max()-bg>6*s: dy=dy-(w*dy).sum()/w.sum(); dx=dx-(w*dx).sum()/w.sum(); rr=np.hypot(dy,dx)
            m=rr<5; return (k-bg)[m].sum(),s*m.sum()**.5,k[rr<5].max()
        for s in near.itertuples():
            f=getattr(s,fb)
            if not f>3 or f>150 or not .2<-2.5*np.log10(s.flux_g/s.flux_r)<1.6: continue
            v=ap(s.ra,s.dec)
            if v and v[0]>15*v[1]: Z.append((v[0]/f,f,-2.5*np.log10(s.flux_g/s.flux_r)))
        v=ap(R,D)
        if v: q=v
    if q is None or len(Z)<4: print('few',r.observationID,b,len(Z)); continue
    z=np.array(Z); col=np.polyfit(z[:,2],z[:,0]/np.median(z[:,0]),1) if len(z)>8 else [0,1]; gr=.25; zz=np.median(z[:,0])*(np.polyval(col,gr) if len(z)>8 else 1); sp=1.48*np.median(abs(z[:,0]/np.median(z[:,0])-np.polyval(col,z[:,2]))); rows.append((b,2000+(r.mjd-51544.5)/365.25,q[0]/zz*3.631,q[1]/zz*3.631,sp,len(z)))
T=pd.DataFrame(rows,columns='band yr f e star_scatter n'.split()); T['night']=T.yr.round(2); T.to_csv('gd/cfht_mp.csv',index=False); print(T.round(3).to_string()); print(T.groupby(['band','night']).f.agg(['median','std','count']).round(2)); print('Legacy g,r,i uJy', [round(10**((23.9-m)/2.5),2) for m in(21.45,21.20)])
