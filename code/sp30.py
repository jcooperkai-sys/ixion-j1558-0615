import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt,pandas as pd
from spec import get; from scipy.ndimage import gaussian_filter1d as G
q=pd.read_parquet('cut/dq.pq'); rr=get([int(q.targetid[30])]); print([(r.data_release,r.specprimary,r.redshift) for r in rr]); r=rr[0]; w=np.array(r.wavelength);F=np.array(r.flux);v=np.array(r.ivar); np.savez('cut/sp30.npz',w=w,F=F,v=v); s=G(F*v,1.5)/np.maximum(G(v,1.5),1e-9); e=G(v,1.5)**-.5/2.3
f,ax=plt.subplots(5,1,figsize=(20,18))
for a,(l,h) in zip(ax,((4200,4600),(4600,5300),(5300,6200),(6200,7700),(7700,9800))):
    m=(w>l)&(w<h); a.plot(w[m],s[m],'k',lw=.8); a.plot(w[m],e[m],'r',lw=.5); a.set_xlim(l,h); a.set_ylim(0,np.percentile(s[m],99.8)*1.1); a.xaxis.set_major_locator(plt.MaxNLocator(20)); a.grid(alpha=.3)
plt.tight_layout(); plt.savefig('sheets/sp30.png',dpi=65)
