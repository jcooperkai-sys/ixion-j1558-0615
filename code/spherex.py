"""Forced SPHEREx photometry at one position with neighbours fitted together. spherex.py tag ra dec [max]"""
import sys,io,subprocess,re,warnings,json,os,concurrent.futures as cf
import numpy as np,pandas as pd
from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates
from scipy.interpolate import RegularGridInterpolator
warnings.filterwarnings('ignore')
tag,ra,de=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]); I='https://irsa.ipac.caltech.edu/TAP/sync'
def q(s): return pd.read_csv(io.BytesIO(subprocess.run(['curl','-s','-m','300','-G',I,'--data-urlencode','QUERY='+s,'-d','FORMAT=csv'],capture_output=True).stdout))
L=q(f"select obs_id,access_url,em_min,t_min from spherex.obscore where CONTAINS(POINT('ICRS',{ra},{de}),s_region)=1"); L=L.drop_duplicates('access_url')
N=q(f"select ra,dec,w1mpro,w2mpro from catwise_2020 where CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},0.0125))=1 and w1mpro<17.6")
d=np.hypot((N.ra-ra)*np.cos(np.radians(de)),N.dec-de)*3600; N=N[d>4]; print(len(L),'images',len(N),'neighbours',flush=True)
if len(sys.argv)>4: L=L.sample(min(len(L),int(sys.argv[4])),random_state=3)
P=[(ra,de)]+list(zip(N.ra,N.dec)); BAD=sum(1<<b for b in (0,1,2,4,6,7,9,10,11,14,15,17,19)); cos=np.cos(np.radians(de))
def one(r):
    m=re.search(r'\?((\d{4}W\d\d_\w+?)_\d+_\d)/(D\d)',r.access_url)
    for k in range(3):
        try:
            t=subprocess.run(['curl','-s','-m','90',r.access_url],capture_output=True).stdout.decode(); u=re.search(r'https://[^<"& ]+/level2/[^<"& ]+\.fits',t)[0]
            b=subprocess.run(['curl','-s','-m','150',f'{u}?center={ra},{de}deg&size=0.03deg'],capture_output=True).stdout; h=fits.open(io.BytesIO(b)); h['EPSF'].data,h['WCS-WAVE'].data,h['IMAGE'].data; break
        except Exception: h=None
    if h is None: return None
    H=h[1].header; w=WCS(H,h); x,y=w.all_world2pix([p[0] for p in P],[p[1] for p in P],0); D=h['IMAGE'].data.astype(float); V=h['VARIANCE'].data.astype(float); F=h['FLAGS'].data; yy,xx=np.mgrid[:D.shape[0],:D.shape[1]]
    ok=(np.hypot(xx-x[0],yy-y[0])<5.2)&np.isfinite(D)&np.isfinite(V)&(V>0)&((F&BAD)==0)
    if ok.sum()<35 or (np.hypot(xx-x[0],yy-y[0])[ok]<1.2).sum()<3: return None
    X=x[0]+1-H['CRPIX1A']; Y=y[0]+1-H['CRPIX2A']; e=h['EPSF'].data; j=np.argmin((e['XCENTER']-X)**2+(e['YCENTER']-Y)**2); ps=e['EPSF'][j].reshape(33,33); ps=ps/ps.sum()*25
    W=h['WCS-WAVE'].data[0]; v=np.array(W[2]).reshape(len(W[1]),len(W[0]),2); wl,bw=RegularGridInterpolator((W[1].astype(float),W[0].astype(float)),v,bounds_error=False,fill_value=None)((Y,X))
    A=[map_coordinates(ps,[(yy[ok]-b)*5+16,(xx[ok]-a)*5+16],order=1,cval=0) for a,b in zip(x,y)]; A=[a for i,a in enumerate(A) if i==0 or a.sum()>.05]; A+=[np.ones(ok.sum()),xx[ok]-x[0],yy[ok]-y[0]]; A=np.array(A).T
    s=np.sqrt(V[ok]); C=np.linalg.pinv((A/s[:,None]).T@(A/s[:,None])); f=C@((A/s[:,None]).T@(D[ok]/s)); chi=(((D[ok]-A@f)/s)**2).sum()/(ok.sum()-A.shape[1])
    ar=abs(np.linalg.det(w.pixel_scale_matrix))*(np.pi/180)**2; k=ar*1e12; return dict(obs=m[1],det=m[3],wl=float(wl),bw=float(bw),f=f[0]*k,e=np.sqrt(C[0,0])*k,chi=chi,mjd=r.t_min)
out=[]
with cf.ThreadPoolExecutor(24) as ex:
    for i,r in enumerate(ex.map(one,L.itertuples())):
        if r: out.append(r)
        if i%100==99: pd.DataFrame(out).to_csv(f'spx/{tag}.csv',index=False); print(i+1,len(out),flush=True)
pd.DataFrame(out).to_csv(f'spx/{tag}.csv',index=False); print('done',len(out))
