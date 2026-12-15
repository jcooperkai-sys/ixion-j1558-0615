"""Roman flux scale: aperture fluxes of stars against star-color predictions. J,H from r-z colors learned on 2MASS over a wide area."""
import sys; sys.argv=['x']; from rc import *; import io; from scipy.spatial import cKDTree; import subprocess
R0,D0=239.574758,6.250624; N={'F062':'001001','F087':'002001','F106':'003001','F129':'004001','F158':'005001','F184':'006001'}
def q(sql): return pd.read_csv(io.StringIO(subprocess.run(['curl','-s','-m','280','-G','https://datalab.noirlab.edu/query/query','-H','X-DL-AuthToken: anonymous.0.0.anon_access','--data-urlencode','sql='+sql,'--data','ofmt=csv&async=false'],capture_output=True).stdout.decode()))
if not os.path.exists('gd/wide2m.csv'):
    b=subprocess.run(['curl','-sL','-m','280',f'https://vizier.idia.ac.za/viz-bin/asu-tsv?-source=II/246/out&-c={R0}%20%2B{D0}&-c.rm=40&-out=RAJ2000,DEJ2000,Jmag,Hmag,Kmag,e_Jmag,e_Hmag,e_Kmag&-out.max=99999'],capture_output=True).stdout.decode(errors='replace'); r=[x.split('\t') for x in b.split('\n') if x and x[0]!='#']; pd.DataFrame(r[3:],columns=r[0]).apply(pd.to_numeric,errors='coerce').to_csv('gd/wide2m.csv',index=False)
    q(f"select ra,dec,flux_g,flux_r,flux_i,flux_z,flux_w1 from ls_dr10.tractor where q3c_radial_query(ra,dec,{R0},{D0},0.67) and type='PSF' and flux_r>30 and flux_r<1500 and flux_z>0 and flux_g>0").to_csv('gd/widels.csv',index=False)
a=pd.read_csv('gd/wide2m.csv'); b=pd.read_csv('gd/widels.csv'); v=lambda r,d:np.c_[(r-R0)*np.cos(np.radians(D0))*3600,(d-D0)*3600]; d,i=cKDTree(v(b.ra,b.dec)).query(v(a.RAJ2000,a.DEJ2000)); k=(d<.6)&(a.e_Jmag<.08)&(a.e_Hmag<.1); a=a[k].reset_index(drop=True); b=b.iloc[i[k]].reset_index(drop=True); print('stars with both',len(a))
J=1594*10**(-.4*a.Jmag)*1e6; Hh=1024*10**(-.4*a.Hmag)*1e6; K=666.7*10**(-.4*a.Kmag)*1e6; rz=-2.5*np.log10(b.flux_r/b.flux_z); z=b.flux_z*3.631; rel={}
for n,f in(('J',J),('H',Hh),('K',K)):
    y=np.log10(f/z); m=np.isfinite(y)&(rz>.2)&(rz<3)
    for _ in range(4): c=np.polyfit(rz[m],y[m],4); s=1.48*np.median(abs(y[m]-np.polyval(c,rz[m]))); m&=abs(y-np.polyval(c,rz))<3*s
    rel[n]=c; print(n,'relation scatter %.3f dex n %d'%(s,m.sum()))
L=pd.read_csv('gd/cal_ls.csv'); o0=f'r01020_p_v01003001005001_239p06x40y55_f158'; G=np.mgrid[-40:41,-40:41]; rr=np.hypot(*G); LB=dict(F062=.617,F087=.869,F106=1.06,F129=1.293,F158=1.577,F184=1.842); res={f:[] for f in N}
for r in L.itertuples():
    x,y,_=xy(o0,r.ra,r.dec)
    if not(50<x<4950 and 50<y<4950) or r.flux_g<=0 or r.flux_z<=0 or r.fracflux_r>.1: continue
    c=-2.5*np.log10(r.flux_r/r.flux_z)
    if not .25<c<2.9: continue
    z=r.flux_z*3.631; w=[.48,.642,.784,.914,1.235,1.662,2.159]; fl=[r.flux_g*3.631,r.flux_r*3.631,r.flux_i*3.631 if r.flux_i>0 else np.nan,z]+[z*10**np.polyval(rel[n],c) for n in 'JHK']; w,fl=np.array(w),np.array(fl); g=np.isfinite(fl)
    for f,n in N.items():
        I=np.load(f'gd/full_{f}.npy',mmap_mode='r'); X,Y=int(round(x)),int(round(y)); t=np.array(I[Y-40:Y+41,X-40:X+41],float); bg=np.nanmedian(np.where(t==0,np.nan,t)[(rr>28)&(rr<40)]); t=np.where(t==0,np.nan,t); 
        if np.isfinite(t[rr<18]).all() and np.isfinite(bg): res[f].append((np.interp(np.log(LB[f]),np.log(w[g]),np.log10(fl[g])),np.log10(max((t-bg)[rr<18].sum()*.0711,1e-3)),c))
out={}
for f,v in res.items():
    v=np.array(v); R=10**(v[:,1]-v[:,0]); p=10**v[:,0]; print(f,'ratio Roman/expected by brightness',[(f'{lo}-{hi}',round(float(np.median(R[(p>lo)&(p<hi)])),2),int(((p>lo)&(p<hi)).sum())) for lo,hi in((5,20),(20,60),(60,150),(150,400),(400,1200),(1200,5000))]); m=(p>15)&(p<300); md=np.median(R[m]); s=1.48*np.median(abs(R[m]-md)); out[f]=(md,s/m.sum()**.5,s); q_=np.polyfit(v[m,2],R[m],1); print('    adopted %.3f +- %.3f, star to star %.3f, color slope %.3f'%(*out[f],q_[0]))
import json; json.dump(out,open('gd/scale.json','w'))
