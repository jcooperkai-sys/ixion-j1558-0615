"""Dated brightness of the quasar: NOIRLab exposures, Pan-STARRS, SDSS, DESI, ZTF forced on stacked seasons, Roman. Constant comparison stars in the same exposures."""
import subprocess,io,pandas as pd,numpy as np
def q(s):
    t=subprocess.run(['curl','-s','-m','280','-G','https://datalab.noirlab.edu/query/query','-H','X-DL-AuthToken: anonymous.0.0.anon_access','--data-urlencode','sql='+s,'--data','ofmt=csv&async=false'],capture_output=True).stdout.decode()
    try: return pd.read_csv(io.StringIO(t))
    except Exception: print(t[:300]); return pd.DataFrame()
d=q("select targetid,mean_mjd,min_mjd,max_mjd,coadd_exptime,coadd_numnight,tsnr2_qso,flux_g,flux_r,flux_z from desi_dr1.zpix where targetid=39627939532248261"); print('DESI',d.to_string())
o=q("select id,ra,dec,gmag,rmag,imag,zmag,ndet,deltamjd,nphot,variable10sig,rmsvar,chivar from nsc_dr2.object where q3c_radial_query(ra,dec,239.574758,6.250624,0.0004)"); print(o.to_string())
if len(o):
    i=o.id.iloc[0]; m=q(f"select mjd,filter,mag_auto,magerr_auto,mag_aper4,magerr_aper4,fwhm,exposure from nsc_dr2.meas where objectid='{i}'"); m.to_csv('gd/nsc.csv',index=False); m['yr']=2000+(m.mjd-51544.5)/365.25; print(len(m)); print(m.sort_values(['filter','mjd'])[['filter','yr','mag_auto','magerr_auto','mag_aper4','magerr_aper4']].round(2).to_string())
