"""ESO and CADC asked again with plain boxes, grouped by instrument, with the same control."""
import subprocess
def c(u,q): return subprocess.run(['curl','-sL','-m','170','-G',u]+sum([['--data-urlencode',x] for x in('REQUEST=doQuery','LANG=ADQL','FORMAT=csv','QUERY='+q)],[]),capture_output=True).stdout.decode(errors='replace').strip()
for n,(r,d) in dict(target=(239.574758,6.250624),control=(150.1,2.2)).items():
    print('==',n); print('ESO',c('https://archive.eso.org/tap_obs/sync',f"select instrument,dp_tech,count(*) as n from dbo.raw where ra between {r-.03} and {r+.03} and dec between {d-.03} and {d+.03} and dp_cat='SCIENCE' group by instrument,dp_tech")[:600])
    print('CADC',c('https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync',f"select o.collection,o.instrument_name,p.dataProductType,count(*) as n,min(p.time_bounds_lower) as t0,max(p.time_bounds_lower) as t1 from caom2.Plane p join caom2.Observation o on p.obsID=o.obsID where intersects(p.position_bounds,circle('ICRS',{r},{d},0.001))=1 and o.collection not in ('NEOSSAT','TESS') group by o.collection,o.instrument_name,p.dataProductType")[:1500])
