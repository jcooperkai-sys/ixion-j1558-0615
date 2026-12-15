"""Every public archive at the position: brightness history, infrared, ultraviolet, X-ray, catalog photometry."""
import subprocess,concurrent.futures as cf
R,D=239.574758,6.250624
def c(*a,t=150): 
    r=subprocess.run(['curl','-sL','-m',str(t),*a],capture_output=True); return r.stdout.decode(errors='replace')
I='https://irsa.ipac.caltech.edu/TAP/sync'
def irsa(q): return c('-G',I,'--data-urlencode','QUERY='+q,'-d','FORMAT=csv')
cone=lambda r:f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{R},{D},{r/3600}))=1"
J={
'ztf':lambda:c(f'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{R}+{D}+0.00042&BANDNAME=g,r,i&FORMAT=csv&BAD_CATFLAGS_MASK=32768'),
'allwise':lambda:irsa(f"select ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w3mpro,w3snr,w4mpro,w4snr,w3flux,w3sigflux,w4flux,w4sigflux from allwise_p3as_psd where {cone(4)}"),
'catwise':lambda:irsa(f"select * from catwise_2020 where {cone(4)}"),
'unwise':lambda:irsa(f"select * from unwise_2019 where {cone(4)}"),
'neowise':lambda:irsa(f"select mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame from neowiser_p1bs_psd where {cone(3)}"),
'ps1mean':lambda:c(f'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra={R}&dec={D}&radius=0.0005'),
'ps1det':lambda:c(f'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detections.csv?ra={R}&dec={D}&radius=0.0004'),
'galex':lambda:c(f'https://catalogs.mast.stsci.edu/api/v0.1/galex/search.json?ra={R}&dec={D}&radius=0.002'),
'gaia':lambda:c('-G','https://gea.esac.esa.int/tap-server/tap/sync','-d','REQUEST=doQuery','-d','LANG=ADQL','-d','FORMAT=csv','--data-urlencode',f"QUERY=select * from gaiadr3.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{R},{D},0.0006))"),
'spherex':lambda:irsa(f"select count(*) as n from spherex.obscore where CONTAINS(POINT('ICRS',{R},{D}),s_region)=1"),
'dust':lambda:c(f'https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr={R}+{D}+equ+j2000'),
'ls':lambda:c('-X','POST','https://datalab.noirlab.edu/query/query','-G','-H','X-DL-AuthToken: anonymous.0.0.anon_access','--data-urlencode',f"sql=select ls_id,type,ra,dec,flux_g,flux_r,flux_i,flux_z,flux_w1,flux_w2,flux_w3,flux_w4,flux_ivar_g,flux_ivar_r,flux_ivar_i,flux_ivar_z,flux_ivar_w1,flux_ivar_w2,flux_ivar_w3,flux_ivar_w4,ebv,shape_r,nobs_g,nobs_r,nobs_z from ls_dr10.tractor where q3c_radial_query(ra,dec,{R},{D},0.0012)",'-d','ofmt=csv&async=false','-X','GET'),
}
import os; os.makedirs('gd',exist_ok=True)
with cf.ThreadPoolExecutor(8) as ex:
    for k,f in {k:ex.submit(v) for k,v in J.items()}.items(): t=f.result(); open(f'gd/{k}.txt','w').write(t); print('=====',k,len(t)); print(t[:700] if k!='dust' else [l.strip() for l in t.split('\n') if 'mean' in l.lower() or 'mag' in l][:8])
