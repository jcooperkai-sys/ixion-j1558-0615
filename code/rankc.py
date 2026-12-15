"""Ring light 0.66-1.65 arcsec around quasars at z 1.8-3.5, from saved stamps. Median over 8 slices, so a single neighbor does not count."""
import numpy as np,pandas as pd; rows=[]
for n in('dq','mq'):
    a=np.load(f'cut/{n}.npy',mmap_mode='r'); u=pd.read_parquet(f'cut/{n}.pq').reset_index(drop=True); zc='flux' if n=='dq' else next((c for c in('redshift','z') if c in u),None); print(n,a.shape,zc,flush=True); S=a.shape[1]//2; yy,xx=np.mgrid[-S:S+1,-S:S+1]; r=np.hypot(yy,xx); th=np.arctan2(yy,xx)
    for i in range(len(u)):
        z=u[zc][i]
        if not(1.8<z<3.5) or u.used[i]=='': continue
        k=np.array(a[i],float); k=k-np.median(k[r>S*.7]); b=u.used[i][-5:].strip('_'); s=[k[(r>12)&(r<30)&(abs((th+np.pi)/(np.pi/4)-j-.5)<.5)].mean() for j in range(8)]; rows.append((n,i,u.ra[i],u.dec[i],z,u.used[i][-4:],np.sort(s)[2]*np.pi*756*.0711,k[r<8].sum()*.0711,1.48*np.median(abs(k[r>S*.7]))))
d=pd.DataFrame(rows,columns='src i ra dec z band ring core noise'.split()).drop_duplicates(['ra','dec']); d['ratio']=d.ring/d.core; print(len(d),d.band.value_counts().to_dict()); print(d.sort_values('ring',ascending=False).head(12).round(4).to_string()); print('median ring',d.ring.median(),'spread',d.ring.quantile([.16,.84]).tolist())
R=d[d.band.isin(['f129','f158','f184','f146','f213'])].copy(); w={b:g[g.core>150].ratio.quantile(.3) for b,g in R.groupby('band')}; print('star wing share from bright quasars',w); R['host']=R.ring-R.core*R.band.map(w).fillna(.1); R['hr']=R.host/R.core; T=R.sort_values('host',ascending=False).head(20); print(T.round(4).to_string()); o=R[(abs(R.ra-239.574758)<.0005)]; print(o.to_string(),'rank by host light',(R.host>o.host.iloc[0]).sum()+1,'by host share',(R.hr>o.hr.iloc[0]).sum()+1,'of',len(R))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
A=dict(dq=np.load('cut/dq.npy',mmap_mode='r'),mq=np.load('cut/mq.npy',mmap_mode='r')); f,ax=plt.subplots(4,5,figsize=(18,15))
for x,t in zip(ax.flat,R.sort_values('hr',ascending=False).head(20).itertuples()):
    k=np.array(A[t.src][t.i],float); k=(k-np.median(k))/t.noise; x.imshow(np.arcsinh(k/2),origin='lower',cmap='gray_r',vmin=-.5,vmax=3.2); x.axis('off'); x.set_title(f'{t.src}{t.i} z{t.z:.2f} {t.band} host {t.host:.1f} share {t.hr:.2f}',fontsize=9)
plt.tight_layout(); plt.savefig('sheets/rank.png',dpi=65)
G=R[R.core>2]; print('well seen',len(G),'ours by share',(G.hr>o.hr.iloc[0]).sum()+1,'next',G.sort_values('hr',ascending=False).hr.head(4).round(2).tolist()); t=R[(R.src=='mq')&(R.i==769)]; print(t.to_string())
