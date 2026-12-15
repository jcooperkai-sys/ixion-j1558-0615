"""Any existing spectrum or deep image in observatory archives. Each archive is also asked about the Infinity Galaxy region as a control."""
import subprocess,io
P=dict(target=(239.574758,6.250624),control=(150.1,2.2))
def c(u,**d):
    a=['curl','-sL','-m','120','-G',u]
    for k,v in d.items(): a+=['--data-urlencode',f'{k}={v}']
    return subprocess.run(a,capture_output=True).stdout.decode(errors='replace')
for n,(r,d) in P.items():
    print('=====',n); g=lambda t:print(t[0],'lines',len(t[1].strip().splitlines()),'|',t[1].strip()[:700].replace('\n',' // '))
    T=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC='30')
    g(('ESO raw',c('https://archive.eso.org/tap_obs/sync',QUERY=f"select top 30 instrument,dp_cat,dp_tech,exposure,prog_id,release_date from dbo.raw where contains(point('',ra,dec),circle('',{r},{d},0.02))=1 and dp_cat='SCIENCE'",**T)))
    g(('ESO products',c('https://archive.eso.org/tap_obs/sync',QUERY=f"select top 30 instrument_name,dataproduct_type,t_exptime,obs_release_date from ivoa.ObsCore where intersects(s_region,circle('',{r},{d},0.001))=1",**T)))
    g(('ALMA',c('https://almascience.nrao.edu/tap/sync',QUERY=f"select top 30 proposal_id,band_list,target_name,obs_release_date from ivoa.obscore where contains(point('ICRS',s_ra,s_dec),circle('ICRS',{r},{d},0.02))=1",**T)))
    g(('Gemini',c(f'https://archive.gemini.edu/jsonsummary/canonical/science/ra={r-.02:.3f}-{r+.02:.3f}/dec={d-.02:.3f}-{d+.02:.3f}')))
    g(('CADC',c('https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync',QUERY=f"select top 40 o.collection,o.instrument_name,p.dataProductType,p.energy_bandpassName,p.time_exposure,p.dataRelease from caom2.Plane p join caom2.Observation o on p.obsID=o.obsID where intersects(p.position_bounds,circle('ICRS',{r},{d},0.001))=1 and o.collection not in ('NEOSSAT','TESS')",**T)))
    for i in('mosfire','nires','nirspec','osiris','kcwi','deimos','lris','esi','kmos'): 
        t=c('https://koa.ipac.caltech.edu/TAP/sync',QUERY=f"select koaid,targname,koaimtyp from koa_{i} where contains(point('icrs',ra,dec),circle('icrs',{r},{d},0.05))=1",FORMAT='csv',MAXREC='20',REQUEST='doQuery',LANG='ADQL'); print('  Keck',i,len(t.strip().splitlines())-1,t[:90].replace('\n',' ') if 'rror' in t else '')
    g(('Euclid',c('https://irsa.ipac.caltech.edu/TAP/sync',QUERY=f"select top 10 tileid,ra,dec from euclid_q1_mosaics where contains(point('ICRS',ra,dec),circle('ICRS',{r},{d},0.4))=1",FORMAT='csv')))
