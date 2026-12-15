"""Gemini records through the Canadian mirror, with a control; and what lensing a disk at 2.2739 would do to the quasar."""
import subprocess,numpy as np
def c(q): return subprocess.run(['curl','-sL','-m','170','-G','https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync']+sum([['--data-urlencode',x] for x in('REQUEST=doQuery','LANG=ADQL','FORMAT=csv','QUERY='+q)],[]),capture_output=True).stdout.decode(errors='replace').strip()
for n,(r,d) in dict(target=(239.574758,6.250624),control=(150.1,2.2)).items():
    for nm,w in(('footprint',f"intersects(p.position_bounds,circle('ICRS',{r},{d},0.02))=1"),('pointing',f"o.targetPosition_coordinates_cval1 between {r-.05} and {r+.05} and o.targetPosition_coordinates_cval2 between {d-.05} and {d+.05}")):
        print(n,nm,c(f"select o.instrument_name,p.dataProductType,count(*) as n from caom2.Plane p join caom2.Observation o on p.obsID=o.obsID where o.collection='GEMINI' and {w} group by o.instrument_name,p.dataProductType").replace('\n',' | ')[:600])
print('newest Gemini record',c("select max(p.time_bounds_lower) as t from caom2.Plane p join caom2.Observation o on p.obsID=o.obsID where o.collection='GEMINI'").replace('\n',' ')[:200])
from astropy.cosmology import Planck18 as C
f=(C.angular_diameter_distance_z1z2(2.2739,2.5665)/C.angular_diameter_distance(2.5665)).value
for s in(150,200,250,300): t=4*np.pi*(s/299792.458)**2*f*206265; print('spread',s,'km/s: Einstein radius %.3f"'%t,'two images up to %.2f" apart'%(2*t),'magnification at 0.05, 0.1, 0.13":',[round(2*t/b if b<t else 1+t/b,1) for b in(.05,.1,.13)])
d=np.load('cut/deep_dq30w.npz')
from scipy.ndimage import gaussian_filter
import io,contextlib
for b in('F062','F087','F106'):
    k=d[b]-np.median(d[b]); H=636; G=np.mgrid[-12:13,-12:13]
    def shape(y,x):
        s=k[y-12:y+13,x-12:x+13]; w=np.exp(-(G[0]**2+G[1]**2)/2/2.5**2); 
        for _ in range(15): I=(s*w).sum(); a,c_=(s*w*G[0]).sum()/I,(s*w*G[1]).sum()/I; w=np.exp(-((G[0]-a)**2+(G[1]-c_)**2)/2/2.5**2)
        I=(s*w).sum(); A=(s*w*(G[0]-a)**2).sum()/I; B=(s*w*(G[1]-c_)**2).sum()/I; X=(s*w*(G[0]-a)*(G[1]-c_)).sum()/I; return round(float((A+B)**.5*.055),4),round(float(np.hypot(A-B,2*X)/(A+B)),3)
    P=[]
    for y,x in((840,550),(47,674),(258,140),(845,912),(1242,625)):
        t=k[y-6:y+7,x-6:x+7]; i=np.unravel_index(t.argmax(),t.shape); P.append((y-6+i[0],x-6+i[1]))
    t=k[H-6:H+7,H-6:H+7]; i=np.unravel_index(t.argmax(),t.shape); print(b,'width(arcsec), stretch: quasar',shape(H-6+i[0],H-6+i[1]),'stars',[shape(*p) for p in P])
