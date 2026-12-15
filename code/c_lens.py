"""Foreground group at z 0.163: members, spread, and how much it magnifies and stretches the disk."""
import numpy as np,pandas as pd; from astropy.cosmology import Planck18 as C; c=299792.458; r0,d0=239.574758,6.250624
d=pd.read_csv('gd/grp.csv').drop_duplicates('targetid'); d['E']=(d.mean_fiber_ra-r0)*np.cos(np.radians(d0))*3600; d['N']=(d.mean_fiber_dec-d0)*3600; d['r']=np.hypot(d.E,d.N); g=d[abs(d.z-.1637)<.0045].sort_values('r'); print(g[['r','E','N','z']].round(4).head(40).to_string())
for R in(150,250,400): k=g[g.r<R]; v=c*(k.z-k.z.median())/(1+k.z.median()); k=k[abs(v)<1000]; v=c*(k.z-k.z.median())/(1+k.z.median()); n=len(v); s=np.sort(v); w=np.arange(1,n)*np.arange(n-1,0,-1); G=np.sqrt(np.pi)/(n*(n-1))*(w*np.diff(s)).sum(); print('within',R,'n',n,'z %.4f'%k.z.median(),'spread %.0f km/s'%G,'center E %.0f N %.0f'%(k.E.median(),k.N.median()))
zl,zs=.163,2.5665; f=(C.angular_diameter_distance_z1z2(zl,zs)/C.angular_diameter_distance(zs)).value; sis=lambda s:4*np.pi*(s/c)**2*f*206265; print('kpc per arcsec at lens',C.kpc_proper_per_arcmin(zl).value/60)
L=pd.read_csv('gd/lsgal.csv'); L['E']=(L.ra-r0)*np.cos(np.radians(d0))*3600; L['N']=(L.dec-d0)*3600; L['r']=np.hypot(L.E,L.N); print(L.sort_values('r').round(2).head(12).to_string())
for s in(150,200,250): t=sis(s); print('near galaxy 13.0" sigma',s,'Einstein radius %.2f" magnification %.2f stretch %.3f'%(t,1/(1-t/13),1/(1-t/13)))
for s in(300,450,600): 
    for rr in(60,100): t=sis(s); print('group sigma',s,'center at',rr,'" magnification %.2f'%(1/(1-t/rr)))
