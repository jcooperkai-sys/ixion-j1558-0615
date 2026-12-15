"""Quasar emission lines: widths, strengths, shifts, black hole mass, with errors from noise copies."""
import numpy as np; from scipy.optimize import least_squares; from astropy.cosmology import Planck18 as C
d=np.load('cut/sp30.npz'); w,F,v=d['w'],d['F'],d['v']; ok=v>0; z0=2.5665; c0=299792.458
ebv=.045; k=lambda l:3.1*ebv*np.interp(1e4/l,[1,1.25,1.8,2.3,2.8],[.4,.53,.8,1.2,1.42]); F=F*10**(.4*k(w)); v=v*10**(-.8*k(w)); rng=np.random.default_rng(0)
Zabs=[2.2739]; AL=[1302.17,1304.37,1334.53,1393.76,1402.77,1526.71,1548.2,1550.77,1608.45,1670.79,2344.2,2374.5,2382.8,2586.7,2600.2,2796.35,2803.53]
mask=ok.copy()
for z in Zabs:
    for l in AL: mask&=abs(w-l*(1+z))>7
mask&=abs(w-5578)>6; mask&=~((w>7590)&(w<7700))
def pw(p,x): return p[0]*(x/6000)**p[1]
win=[(1275,1290),(1350,1365),(1445,1475),(1690,1740),(1975,2000),(2150,2200)]; m=np.zeros(len(w),bool)
for a,b in win: m|=(w>a*(1+z0))&(w<b*(1+z0))
m&=mask
def cont(F): return least_squares(lambda p:(pw(p,w[m])-F[m])*v[m]**.5,[.6,-1.2]).x
def lin(F,comp,rng_,n):
    p=cont(F); q=mask&(w>rng_[0]*(1+z0))&(w<rng_[1]*(1+z0)); x,y,s=w[q],F[q]-pw(p,w[q]),v[q]**-.5; v0=[];lo=[];hi=[]
    for l,ng in comp:
        for j in range(ng): v0+=[.4,0.,[4000,1500,9000][j]/2.355]; lo+=[0,-4000,500]; hi+=[20,4000,7000]
    def mod(u,x,only=None):
        o=np.zeros(len(x)); i=0
        for n_,(l,ng) in enumerate(comp):
            for j in range(ng):
                vv=(x/(l*(1+z0))-1)*c0; 
                if only is None or only==n_: o+=u[i]*np.exp(-.5*((vv-u[i+1])/u[i+2])**2)
                i+=3
        return o
    o=least_squares(lambda u:(mod(u,x)-y)/s,v0,bounds=(lo,hi),max_nfev=400); l=comp[n][0]; X=np.linspace((l-60)*(1+z0),(l+60)*(1+z0),8000); Y=mod(o.x,X,n); vv=(X/(l*(1+z0))-1)*c0; hm=vv[Y>Y.max()/2]; fl=np.trapz(Y,X); cw=pw(p,np.array([l*(1+z0)]))[0]; cum=np.cumsum(Y)/Y.sum(); med=np.interp(.5,cum,vv); s2=np.sqrt(((vv-np.average(vv,weights=Y))**2*Y).sum()/Y.sum())
    return np.array([hm[-1]-hm[0],vv[Y.argmax()],med,fl,fl/cw/(1+z0),s2,2*o.cost/(q.sum()-len(v0))])
p=cont(F); P=np.array([cont(F+rng.normal(size=len(w))*np.where(ok,v,1)**-.5*ok) for _ in range(100)]); print('continuum at 6000A %.3f slope f_lambda %.2f +- %.2f'%(p[0],p[1],P[:,1].std()))
DL=C.luminosity_distance(z0).to('cm').value; L=lambda l:4*np.pi*DL**2*pw(p,l*(1+z0))*1e-17*l*(1+z0)
for l in(1350,1450,3000): print('lambda L_lambda',l,'log %.2f'%np.log10(L(l)))
Lb=3.81*L(1350); print('M1450 %.2f'%(-2.5*np.log10(L(1450)*1450/3e18/1450/(4*np.pi*(3.086e19)**2)*1450/1450)-48.6),'log Lbol %.2f'%np.log10(Lb))
T={'CIV':([(1549.06,2),(1640.42,1),(1663.48,1)],(1480,1690),0),'HeII':([(1549.06,2),(1640.42,1),(1663.48,1)],(1480,1690),1),'CIII]':([(1908.73,1),(1892.03,1),(1857.4,1)],(1825,1975),0),'SiIV+OIV]':([(1398.33,1)],(1365,1440),0),'Lya':([(1215.67,2),(1240.14,1),(1262.6,1)],(1212,1290),0),'NV':([(1215.67,2),(1240.14,1),(1262.6,1)],(1212,1290),1)}
out={}
for n,a in T.items():
    b=lin(F,*a); E=np.array([lin(F+rng.normal(size=len(w))*np.where(ok,v,1)**-.5*ok,*a) for _ in range(40)]); e=1.48*np.median(abs(E-np.median(E,0)),0); out[n]=(b,E); print(n,'FWHM %.0f+-%.0f peak shift %.0f+-%.0f median shift %.0f+-%.0f km/s flux %.1f+-%.1f e-17 rest EW %.0f+-%.0f A sigma %.0f chi2 %.2f'%(b[0],e[0],b[1],e[1],b[2],e[2],b[3],e[3],b[4],e[4],b[5],b[6]))
b,E=out['CIV']; f=lambda fw:6.66+.53*np.log10(L(1350)/1e44)+2*np.log10(fw/1e3); bl=-b[2]; fc=b[0]/(.41*max(bl,0)/1e3+.62); co=6.71+.53*np.log10(L(1350)/1e44)+2*np.log10(fc/1e3)
print('log MBH Vestergaard-Peterson %.2f (noise %.2f); Coatman-corrected %.2f (blueshift %.0f)'%(f(b[0]),np.std(np.log10(E[:,0])*2),co,bl)); fc3=out['CIII]'][0][0]; print('CIII] width based (FWHM ~ MgII), log MBH %.2f'%(6.86+.5*np.log10(L(3000)/1e44)+2*np.log10(fc3/1e3)))
for q in(f(b[0]),co): LE=1.26e38*10**q; print('log M %.2f Eddington share %.2f  growth Msun/yr %.1f'%(q,Lb/LE,Lb/(.1*9e20)/6.3e25))
