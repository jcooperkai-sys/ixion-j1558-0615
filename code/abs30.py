"""Metal lines in front of quasar 30: redshift search over the whole range, then strengths."""
import numpy as np; from scipy.ndimage import gaussian_filter1d as G,median_filter
d=np.load('cut/sp30.npz'); w,F,v=d['w'],d['F'],d['v']; s=np.where(v>0,F,np.nan); g=v>0
c=np.interp(w,w[g],median_filter(F[g],101)); c=np.interp(w,w[g],G(median_filter(F[g],91),20)); dv=69.; lw=np.log(w)
L=dict(OI1302=1302.17,SiII1304=1304.37,CII1334=1334.53,SiIV1393=1393.76,SiIV1402=1402.77,SiII1526=1526.71,CIV1548=1548.2,CIV1550=1550.77,FeII1608=1608.45,AlII1670=1670.79,AlIII1854=1854.72,AlIII1862=1862.79,ZnII2026=2026.14,FeII2344=2344.21,FeII2374=2374.46,FeII2382=2382.77,FeII2586=2586.65,FeII2600=2600.17,MgII2796=2796.35,MgII2803=2803.53,MgI2852=2852.96)
def ew(l,z,hw=4.):
    m=(abs(w-l*(1+z))<hw)&g
    if m.sum()<5: return np.nan,np.nan
    dw=.8; return (1-F[m]/c[m]).sum()*dw/(1+z),np.sqrt((1/v[m]/c[m]**2).sum())*dw/(1+z)
zz=np.arange(.3,2.56,.0005); K=['FeII2344','FeII2382','FeII2586','FeII2600','MgII2796','MgII2803','SiII1526','AlII1670','CIV1548','CIV1550']
S=[]
for z in zz:
    q=[ew(L[k],z) for k in K if 4450<L[k]*(1+z)<9750]; q=np.array([a for a in q if np.isfinite(a[0])]); S.append((np.clip(q[:,0]/q[:,1],-3,8)).sum()/np.sqrt(len(q)) if len(q)>1 else 0)
S=np.array(S); u=S.copy()
for _ in range(6): i=u.argmax(); print('z %.4f score %.1f'%(zz[i],u[i])); u[abs(zz-zz[i])<.02]=-9
z0=zz[S.argmax()]; Z=np.arange(z0-.003,z0+.003,.0001); T=[sum(ew(L[k],z,2.5)[0] for k in('FeII2600','MgII2796','MgII2803','FeII2382','AlII1670')) for z in Z]; z0=Z[int(np.argmax(G(T,3)))]; print('z',z0)
for k,l in L.items(): a,b=ew(l,z0); print(k,'%.1f rest EW %.2f +- %.2f A  S/N %.1f'%(l*(1+z0),a,b,a/b))
for z in(2.5665,2.5550,2.5750):
    print(z,{k:tuple(np.round(ew(L[k],z),2)) for k in('SiII1526','CIV1548','AlII1670','MgII2796') })
print('velocity apart km/s',299792*((3.5665**2-(1+z0)**2)/(3.5665**2+(1+z0)**2)))
