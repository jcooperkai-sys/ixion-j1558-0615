"""Control for the SDSS epoch: the same runs against Legacy for ordinary point sources of the same brightness."""
import pandas as pd,numpy as np,io; from scipy.spatial import cKDTree
d=pd.read_csv('gd/sdss.csv',comment='#'); l=pd.read_csv('gd/lsfield.csv'); print(list(l.columns)[:14]); c=np.cos(np.radians(6.25)); t='type' in l
if t: l=l[l.type=='PSF']
l=l.reset_index(drop=True); s,i=cKDTree(np.c_[l.ra*c,l.dec]).query(np.c_[d.ra*c,d.dec]); d['lr']=l.flux_r.values[i]; d['s']=s*3600; d=d[d.s<1]
for (run,mjd),g in d.groupby(['run',d.mjd_r.round(0)]): 
    k=g[(g.lr>5)&(g.lr<25)]; r=k.psfFlux_r/k.lr; print('run',run,mjd,'n',len(k),'SDSS/Legacy median %.2f'%r.median(),'scatter %.2f'%(1.48*abs(r-r.median()).median()),'share below 0.45: %.3f'%(r<.45).mean())
