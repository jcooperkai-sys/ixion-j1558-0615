"""Did the quasar fade? Roman fluxes of the quasar and of every field object against Legacy Survey fluxes, same aperture."""
import numpy as np,subprocess,io,pandas as pd
S=np.load('cut/deep_dq30w.npz'); H=636; R0,D0=239.574758,6.250624
t=subprocess.run(['curl','-s','-m','150','-G','https://datalab.noirlab.edu/query/query','-H','X-DL-AuthToken: anonymous.0.0.anon_access','--data-urlencode',f"sql=select type,ra,dec,flux_g,flux_r,flux_i,flux_z,flux_ivar_g,flux_ivar_r,flux_ivar_i,flux_ivar_z,shape_r,mjd_min,mjd_max,nobs_g,nobs_r,nobs_i,nobs_z from ls_dr10.tractor where q3c_radial_query(ra,dec,{R0},{D0},0.0125)",'--data','ofmt=csv&async=false'],capture_output=True).stdout.decode()
if not t.startswith('type'): print(t[:300])
L=pd.read_csv(io.StringIO(t)); L.to_csv('gd/lsfield.csv',index=False); L['x']=H-(L.ra-R0)*np.cos(np.radians(D0))*3600/.055; L['y']=H+(L.dec-D0)*3600/.055
yy,xx=np.mgrid[:1273,:1273]; rows=[]
for r in L.itertuples():
    if not(30<r.x<1240 and 30<r.y<1240): continue
    o=[]
    for b in('F062','F087'):
        k=S[b]; d=np.hypot(yy-r.y,xx-r.x); bg=np.median(k[(d>28)&(d<40)]) if (d<40).sum() else 0; o.append(((k-bg)[d<18].sum())*.0711)
    rows.append((r.type,r.ra,r.dec,r.flux_g*3.631,r.flux_r*3.631,r.flux_i*3.631,r.flux_z*3.631,*o,r.shape_r,r.flux_r*r.flux_ivar_r**.5))
T=pd.DataFrame(rows,columns='type ra dec g r i z F062 F087 size snr'.split()); T['R62']=T.F062/T.r; T['R87']=T.F087/T.z; T['gr']=-2.5*np.log10(T.g/T.r); T['off']=np.hypot((T.ra-R0)*.994,T.dec-D0)*3600
print(T[T.snr>25].sort_values('off').round(2).to_string()); u=T[(T.snr>25)&(T.off>3)]; print('others F062/r median %.2f spread %.2f n %d; stars only %s'%(u.R62.median(),1.48*(u.R62-u.R62.median()).abs().median(),len(u),u[u.type=='PSF'].R62.round(2).tolist())); q=L[np.hypot((L.ra-R0)*.994,L.dec-D0)*3600<1]; print(q[[c for c in q if 'mjd' in c]].T.to_string())
