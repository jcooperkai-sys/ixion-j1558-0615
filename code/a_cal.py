"""Empirical Roman flux scale for this visit: stars in the same 4.6 arcmin coadd against Legacy griz and UKIDSS or 2MASS JHK, interpolated to each Roman band."""
import sys; sys.argv=['x']; from rc import *; import io; from scipy.ndimage import maximum_filter,gaussian_filter
R0,D0=239.574758,6.250624; N={'F062':'001001','F087':'002001','F106':'003001','F129':'004001','F158':'005001','F184':'006001'}; I={}
for f,n in N.items():
    p=W+f'gd/full_{f}.npy'; o=f'r01020_p_v01003001{n}_239p06x40y55_{f.lower()}'
    if not os.path.exists(p): np.save(p,rows(o,0,5000)); print(f,flush=True)
    I[f]=(np.load(p,mmap_mode='r'),o)
def q(sql): return pd.read_csv(io.StringIO(subprocess.run(['curl','-s','-m','280','-G','https://datalab.noirlab.edu/query/query','-H','X-DL-AuthToken: anonymous.0.0.anon_access','--data-urlencode','sql='+sql,'--data','ofmt=csv&async=false'],capture_output=True).stdout.decode()))
x0,y0,_=xy(I['F158'][1],R0,D0); print('object pixel',x0,y0)
L=q(f"select type,ra,dec,flux_g,flux_r,flux_i,flux_z,flux_ivar_r,flux_ivar_z,fracflux_r,fracflux_z from ls_dr10.tractor where q3c_radial_query(ra,dec,{R0},{D0},0.085) and type='PSF' and flux_r>3"); print('Legacy points',len(L)); L.to_csv('gd/cal_ls.csv',index=False)
def viz(src,cols):
    for h in('vizier.cfa.harvard.edu','vizier.idia.ac.za'):
        b=subprocess.run(['curl','-sL','-m','200',f'https://{h}/viz-bin/asu-tsv?-source={src}&-c={R0}%20%2B{D0}&-c.rm=5.2&-out={cols}&-out.max=99999'],capture_output=True).stdout.decode(errors='replace'); r=[x.split('\t') for x in b.split('\n') if x and x[0]!='#']
        if len(r)>3: return pd.DataFrame(r[3:],columns=r[0]).apply(pd.to_numeric,errors='coerce')
U=viz('II/319/las9','RAJ2000,DEJ2000,Ymag,Jmag1,Hmag,Kmag,e_Jmag1,e_Hmag,e_Kmag'); T2=viz('II/246/out','RAJ2000,DEJ2000,Jmag,Hmag,Kmag'); print('UKIDSS',None if U is None else len(U),'2MASS',None if T2 is None else len(T2)); 
if U is not None: U.to_csv('gd/cal_uk.csv',index=False)
if T2 is not None: T2.to_csv('gd/cal_2m.csv',index=False)
