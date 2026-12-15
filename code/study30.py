"""Study of the giant disk: stars, dust and star birth from colors; light profile; arms; tilt; neighbors of the same color; radio limit."""
import numpy as np,io,contextlib,pickle,glob,warnings; warnings.filterwarnings('ignore')
with contextlib.redirect_stdout(io.StringIO()): exec(open('disk30.py').read().split("v0=[60")[0]); exec("import photoz as pz")
from astropy.table import Table; from astropy.cosmology import Planck18 as C; from scipy.optimize import nnls; from scipy.ndimage import gaussian_filter as GF,maximum_filter,map_coordinates,rotate
P,Q,g0=pickle.load(open('cut/disk30.pkl','rb')); sub={}; tot={}; R0=np.hypot(yy-1,xx); rng=np.random.default_rng(4)
for b in S.files:
    c,sky,p=base[b]; k=S[b]-np.median(S[b]); big=k[H-120:H+121,H-120:H+121]; r=np.hypot(*np.mgrid[-120:121,-120:121]); d=k[H-N:H+N+1,H-N:H+N+1]-np.median(big[(r>75)&(r<115)]); q=d-pt(Q[b][0]/A,g0[8],g0[9],p); mm=~m&(np.hypot(xx,yy)<60) if 'm' in globals() else None
    sub[b]=q
m=~((yy<-22)&(xx<4)&(xx>-34))&~(np.hypot(xx-42,yy-47)<9)&~(np.hypot(xx-50,yy+27)<11)
for b,q in sub.items():
    f=np.where(m,q,q[::-1,::-1]); sub[b]=q; e=1.48*np.median(abs(S[b]-np.median(S[b]))); tot[b]=(f[R0<40].sum()*A,np.hypot(3*e*(R0<40).sum()**.5*A,.0))
print('total uJy r<2.2"',{b:(round(a,2),round(s,2)) for b,(a,s) in tot.items()})
# stars
t=Table.read('tplp/fsps_QSF_12_v3.param.fits'); n=len(pz.M); raw=pz.M; V=np.array([np.interp(.5477,pz.LG,x)/.5477*3e14 for x in raw]); print('template light/table Lv ratio spread',(V/t['Lv'][:n]/np.median(V/t['Lv'][:n])).round(2))
bands=[pz.BW[b] for b in tot]; f=np.array([v[0] for v in tot.values()])
def fit1(f,e,z):
    s0=pz.S; pz.S=np.array(raw); X=pz.model(z,bands); pz.S=s0; a,rr=nnls(X/e[:,None],f/e); lv=a*V; w=lv/lv.sum(); DL=C.luminosity_distance(z).to('cm').value
    fr=sum(a[i]*np.interp(.5477,pz.LG,raw[i]) for i in range(n)); Lnu=4*np.pi*DL**2*fr*1e-29/(1+z); LV=Lnu*3e18/5477/3.828e33; k=lambda c:(w*np.array(t[c][:n])/np.array(t['Lv'][:n])).sum()*LV
    return rr**2,LV,k('mass'),k('sfr'),(w*np.array(t['Av'][:n])).sum()
for z in(2.5665,2.2739):
    e=np.array([np.hypot(s,.05*a) for a,s in tot.values()]); o=fit1(f,e,z); R=np.array([fit1(f+rng.normal(size=6)*e,e,z) for _ in range(300)]); q=np.percentile(R,[16,50,84],0); print('z',z,'chi2 %.1f'%o[0],'L_V %.2e'%o[1],'stars log %s'%np.log10(q[:,2]).round(2),'star birth Msun/yr',q[:,3].round(0),'Av',q[:,4].round(2))
# tilt and profile
for b in('F129','F158','F184'):
    q=GF(sub[b],1.5); w=m&(R0<40)&(R0>9)
    th=np.arctan2(yy,xx); best=None
    for qa in np.arange(.5,1.01,.05):
        for pa in np.arange(0,180,10):
            c_,s_=np.cos(np.radians(pa)),np.sin(np.radians(pa)); u=xx*c_+(yy-0)*s_; vv=-xx*s_+yy*c_; rr=np.hypot(u,vv/qa)*np.sqrt(qa); res=0; 
            for a0 in range(9,38,3): k=w&(rr>=a0)&(rr<a0+3); res+=q[k].var()*k.sum()
            if best is None or res<best[0]: best=(res,qa,pa)
    print(b,'axis ratio %.2f angle %d -> tilt from face-on %.0f deg'%(best[1],best[2],np.degrees(np.arccos(best[1]))))
re=[]; 
print('radius"   '+'  '.join(f'{x:>6}' for x in('F087','F129','F158','F184'))+'   F129-F158 mag')
for a0 in range(8,44,5):
    k=m&(R0>=a0)&(R0<a0+5); v=[sub[b][k].mean()*A/.055**2 for b in('F087','F129','F158','F184')]; er=[1.48*np.median(abs(S[b]-np.median(S[b])))*A/.055**2*2/k.sum()**.5 for b in('F087','F129','F158','F184')]; re.append((a0+2.5,*v,*er)); print('%.2f  '%((a0+2.5)*.055),' '.join('%.3f(%.3f)'%(x,y) for x,y in zip(v,er)),'  %.2f'%(-2.5*np.log10(v[1]/v[2])))
re=np.array(re); k=re[:,3]>3*re[:,7]; po=np.polyfit(re[k,0]*.055,np.log(re[k,3]),1); print('exponential scale length %.2f" = %.1f kpc'%(-1/po[0],-1/po[0]*8.22))
# arms: Fourier modes on rings, with the same test on 180 deg-free scrambled sky
q=sum(GF(sub[b],1) for b in('F129','F158','F184')); 
for mo in(1,2,3,4):
    o=[]
    for rr in range(10,32,3):
        th=np.linspace(0,2*np.pi,180,endpoint=False); v=map_coordinates(q,[N+rr*np.sin(th),N+rr*np.cos(th)],order=1); ok=map_coordinates(m.astype(float),[N+rr*np.sin(th),N+rr*np.cos(th)],order=0)>.5; X=np.c_[np.ones(ok.sum()),np.cos(mo*th[ok]),np.sin(mo*th[ok])]; a=np.linalg.lstsq(X,v[ok],rcond=None)[0]; o.append((round(float(np.hypot(a[1],a[2])/a[0]),2),int(np.degrees(np.arctan2(a[2],a[1])/mo))))
    print('pattern with',mo,'arms: strength, angle by radius',o)
# neighbors of same color
k={b:GF(S[b]-np.median(S[b]),1.2) for b in('F129','F158','F184')}; s=1.48*np.median(abs(k['F158'])); pk=np.argwhere((k['F158']==maximum_filter(k['F158'],9))&(k['F158']>7*s)); u=np.hypot(*np.mgrid[-5:6,-5:6])<5; L=[]
for y,x in pk:
    if 12<y<1260 and 12<x<1260:
        F={b:((S[b]-np.median(S[b]))[y-5:y+6,x-5:x+6][u].sum()*A) for b in('F087','F129','F158','F184')}; L.append(((x-H)*-.055,(y-H)*.055,*F.values()))
L=np.array(L); br=-2.5*np.log10(np.clip(L[:,3],.01,9e9)/L[:,4]); ok=(L[:,4]>.4)&(br>.45)&(br<1.2)&(-2.5*np.log10(np.clip(L[:,4],.01,9e9)/L[:,5])<.5); dd=np.hypot(L[:,0],L[:,1]); print('objects',(L[:,4]>.4).sum(),'with a jump F129-F158 of .45-1.2 mag',ok.sum()); print(np.c_[L[ok],dd[ok],br[ok]].round(2)[np.argsort(dd[ok])][:12])
for a,b in((2.5,10),(10,20),(20,33)): z=(dd>a)&(dd<b); print('ring',a,b,'red',(z&ok).sum(),'all',(z&(L[:,4]>.4)).sum(),'red per sq arcmin %.1f'%((z&ok).sum()/(np.pi*(b*b-a*a)/3600)))
# radio
from astropy.io import fits; from astropy.wcs import WCS
h=fits.open('cut/lo30.fits')[0]; D=np.squeeze(h.data)*1e3; w=WCS(h.header).celestial; y0,x0=map(float,w.all_world2pix(239.574758,6.250624,0)[::-1]); Y,X=np.mgrid[:D.shape[0],:D.shape[1]]; far=np.hypot(Y-y0,X-x0)*1.5>60; print('LoTSS at quasar mJy/beam %.2f noise %.2f'%(D[int(round(y0)),int(round(x0))],1.48*np.nanmedian(abs(D[far]-np.nanmedian(D[far])))))
