"""Roman flux scale from stars in the same picture, every band and program. Run here on the Ixion field. Appendix A of the paper repeated it in other commissioning fields; those positions are withheld."""
import sys; sys.argv=['x']; from rc import *; import io; from scipy.spatial import cKDTree
def q(sql): return pd.read_csv(io.StringIO(subprocess.run(['curl','-s','-m','280','-G','https://datalab.noirlab.edu/query/query','-H','X-DL-AuthToken: anonymous.0.0.anon_access','--data-urlencode','sql='+sql,'--data','ofmt=csv&async=false'],capture_output=True).stdout.decode()))
R0,D0=239.574758,6.250624; a=pd.read_csv('gd/wide2m.csv'); b=pd.read_csv('gd/widels.csv'); v=lambda r,d:np.c_[(r-R0)*np.cos(np.radians(D0))*3600,(d-D0)*3600]; d,i=cKDTree(v(b.ra,b.dec)).query(v(a.RAJ2000,a.DEJ2000)); k=(d<.6)&(a.e_Jmag<.08)&(a.e_Hmag<.1); a=a[k].reset_index(drop=True); b=b.iloc[i[k]].reset_index(drop=True)
rz=-2.5*np.log10(b.flux_r/b.flux_z); rel={}
for n,f in(('J',1594e6*10**(-.4*a.Jmag)),('H',1024e6*10**(-.4*a.Hmag)),('K',666.7e6*10**(-.4*a.Kmag))):
    y=np.log10(f/b.flux_z/3.631); m=np.isfinite(y)&(rz>.2)&(rz<3)
    for _ in range(4): c=np.polyfit(rz[m],y[m],4); s=1.48*np.median(abs(y[m]-np.polyval(c,rz[m]))); m&=abs(y-np.polyval(c,rz))<3*s
    rel[n]=c
LB=dict(f062=.617,f087=.869,f106=1.06,f129=1.293,f146=1.44,f158=1.577,f184=1.842,f213=2.11); G=np.mgrid[-40:41,-40:41]; rr=np.hypot(*G); A=pd.read_parquet('l3.pq'); REG=pd.read_parquet('reg.pq')
for nm,ra,de,T in(('Ixion field',R0,D0,'dr10'),):
    g=REG[np.hypot((REG.cra-ra)*np.cos(np.radians(de)),REG.cdec-de)*60<3.4]; c=A[A.cell.isin(g.cell)&A.filters.isin([k.upper() for k in LB])&(A.proposal_id!='1022')].sort_values('t_exptime',ascending=False); L=q(f"select ra,dec,flux_r,flux_z,fracflux_r,flux_g from ls_{T}.tractor where q3c_radial_query(ra,dec,{ra},{de},0.085) and type='PSF' and flux_r>3 and flux_z>0"); print(nm,'coadds',len(c),'stars',len(L),flush=True); done=set()
    for o in c.obs_id:
        o=o.replace('_coadd.asdf',''); f=o.split('_')[-1]; key=(o[:6],f)
        if f not in LB or key in done: continue
        try:
            x,y,_=xy(o,ra,de)
            if not(60<x<info(o)['nx']-60 and 60<y<info(o)['ny']-60): continue
            I=rows(o,0,info(o)['ny'])
        except Exception as e: print('  skip',o,repr(e)[:80]); continue
        done.add(key); R=[]
        for s in L.itertuples():
            X,Y,_=xy(o,s.ra,s.dec); cl=-2.5*np.log10(s.flux_r/s.flux_z)
            if not(50<X<I.shape[1]-50 and 50<Y<I.shape[0]-50) or s.fracflux_r>.1 or not .25<cl<2.9: continue
            z=s.flux_z*3.631; w=np.array([.642,.914,1.235,1.662,2.159]); fl=np.array([s.flux_r*3.631,z]+[z*10**np.polyval(rel[n],cl) for n in 'JHK']); ex=10**np.interp(np.log(LB[f]),np.log(w),np.log10(fl)); X,Y=int(round(X)),int(round(Y)); t=np.array(I[Y-40:Y+41,X-40:X+41],float); t[t==0]=np.nan
            if np.isfinite(t[rr<18]).all() and 15<ex<300: R.append(np.nansum((t-np.nanmedian(t[(rr>28)&(rr<40)]))[rr<18])*.0711/ex)
        R=np.array(R); 
        if len(R)>3: print('  ',key,'ratio %.3f +- %.3f n %d'%(np.median(R),1.48*np.median(abs(R-np.median(R)))/len(R)**.5,len(R)),flush=True)
