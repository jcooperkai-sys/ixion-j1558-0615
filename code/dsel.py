"""DESI quasars on Roman pictures that were not viewed in earlier rounds, COSMOS included."""
from rc import *; from scipy.spatial import cKDTree
g=pd.read_parquet(W+'hl.pq').reset_index(drop=True); l=pd.read_parquet(W+'l3.pq'); l=l[~l.proposal_id.isin(['1022'])&l.proposal_id.notna()]; ok=set(l.obs_id.str.extract(r'_(\d+[pm]\d+x\d+y\d+)_')[0]); g=g[g.cell.isin(ok)].reset_index(drop=True)
v=lambda a,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(a)),np.cos(np.radians(d))*np.sin(np.radians(a)),np.sin(np.radians(d))]
e=pd.read_parquet(W+'desi.pq'); e=e[(e.spectype=='QSO')&(e.zwarn==0)].sort_values('deltachi2',ascending=False).drop_duplicates('targetid'); x=pd.DataFrame(dict(ra=e.mean_fiber_ra.values,dec=e.mean_fiber_dec.values,flux=e.z.values,cat='desi',name='desi',targetid=e.targetid.values)); print(len(x))
d,i=cKDTree(v(g.cra,g.cdec)).query(v(x.ra,x.dec)); k=d<np.radians(.0545); x=x[k].reset_index(drop=True); i=i[k]; x['cell']=g.cell.values[i]; p=np.array([pix(g.iloc[j],r.ra,r.dec)[0] for j,r in zip(i,x.itertuples())]); x['x'],x['y']=p.T; x=x[(x.x>60)&(x.x<4940)&(x.y>60)&(x.y<4940)].reset_index(drop=True); print('in pictures',len(x))
t=cKDTree(v(x.ra,x.dec)); drop=set()
for a,b in sorted(t.query_pairs(np.radians(1.2/3600))):
    if a not in drop: drop.add(b)
x=x.drop(index=list(drop)).reset_index(drop=True); s=pd.concat([pd.read_parquet(W+f'{n}.pq')[['ra','dec']] for n in('wb','mq','radall','xr')]); dd,_=cKDTree(v(s.ra,s.dec)).query(v(x.ra,x.dec)); x['old']=dd<np.radians(3/3600); print('viewed before',x.old.sum()); x=x[~x.old].reset_index(drop=True); x.index=x.index; x.to_parquet(W+'dq.pq'); print('to view',len(x),'cosmos',((abs(x.ra-150.12)<.9)&(abs(x.dec-2.2)<.9)).sum())
