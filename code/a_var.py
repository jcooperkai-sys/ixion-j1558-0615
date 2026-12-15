"""Brightness history in g and r from SDSS, Pan-STARRS, Legacy, ZTF, DESI and Roman, and WISE history."""
import pandas as pd,numpy as np,io,subprocess
z=pd.read_csv('gd/ztf.txt'); z['yr']=2018+(z.mjd-58119)/365.25
for f,g in z.groupby('filtercode'):
    print('ZTF',f,len(g),'epochs, median %.2f scatter %.2f median err %.2f limit %.2f'%(g.mag.median(),g.mag.std(),g.magerr.median(),g.limitmag.median())); print('   by year',{int(y):(round(x.mag.median(),2),len(x),round(x.mag.std()/len(x)**.5,2)) for y,x in g.groupby(g.yr.astype(int))})
p=pd.read_csv('gd/ps1mean.txt'); print(p[[c for c in p.columns if c.endswith(('MeanPSFMag','MeanPSFMagErr','MeanPSFMagStd','MeanPSFMagNpt','MeanKronMag','MeanApMag')) or c in('epochMean',)]].T.to_string())
l=pd.read_csv('gd/ls.txt'); 
for r in l.itertuples(): print('Legacy',r.type,round((r.ra-239.574758)*.994*3600,2),round((r.dec-6.250624)*3600,2),{b:(round(22.5-2.5*np.log10(max(getattr(r,'flux_'+b),1e-3)),2),round(1.0857/getattr(r,'flux_'+b)/getattr(r,'flux_ivar_'+b)**.5,2)) for b in('g','r','i','z','w1','w2')},'W3 uJy %.0f+-%.0f W4 %.0f+-%.0f'%(r.flux_w3*3.631,3.631/r.flux_ivar_w3**.5,r.flux_w4*3.631,3.631/r.flux_ivar_w4**.5))
g=pd.read_csv('gd/gaia.txt'); print(g[[c for c in('source_id','ra','dec','parallax','parallax_error','pmra','pmra_error','pmdec','pmdec_error','phot_g_mean_mag','phot_g_mean_flux_over_error','phot_bp_mean_mag','phot_rp_mean_mag','astrometric_excess_noise','phot_variable_flag','in_qso_candidates') if c in g]].T.to_string())
n=pd.read_csv('gd/neowise.txt'); print('neowise',len(n))
d=np.load('cut/sp30.npz'); w,F=d['w'],d['F']; 
for b,(a,c) in dict(g=(4000,5450),r=(5700,7150),z=(8500,9800)).items(): q=(w>a)&(w<c)&(d['v']>0); fl=np.average(F[q]*w[q])/np.average(3e18/w[q])*1e-17*1; fn=(F[q]*w[q]).sum()*1e-17/(3e18/w[q]).sum(); print('DESI synthetic',b,round(-2.5*np.log10(fn)-48.6,2))
