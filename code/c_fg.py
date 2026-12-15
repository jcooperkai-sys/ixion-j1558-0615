"""Sodium and calcium from the foreground galaxy at z 0.1630 in the quasar spectrum; also radio and X-ray limits and line forecasts."""
import numpy as np; from astropy.cosmology import Planck18 as C
d=np.load('cut/sp30.npz'); w,F,v=d['w'],d['F'],d['v']; e=1/np.sqrt(np.maximum(v,1e-9)) if np.median(v)>1e-2 and np.median(F**2*v)>1 else np.sqrt(v)
for l,n in((3934.78,'CaII K'),(3969.59,'CaII H'),(5891.58,'NaI D2'),(5897.56,'NaI D1')):
    o=l*1.163; k=abs(w-o)<4; s=(abs(w-o)>8)&(abs(w-o)<45); c=np.median(F[s]); sd=1.48*np.median(abs(F[s]-c)); dw=np.median(np.diff(w)); print(n,'at %.0f A'%o,'rest width %.2f +- %.2f A'%(((1-F[k]/c).sum()*dw)/1.163,sd/c*dw*k.sum()**.5/1.163))
z=2.5665; DL=C.luminosity_distance(z).to('m').value; a=-.7
for n,nu,S in(('LoTSS 3 sigma',.144,.39e-3),('VLASS 3 sigma',3.,.3e-3)): S5=S*(5/(1+z)/nu)**a; L=4*np.pi*DL**2*S5*1e-26/(1+z); print(n,'log L(5 GHz) < %.2f W/Hz'%np.log10(L),'radio loudness < %.1f now, < %.1f when bright'%(S5*1e6/(5.5*(4400*(1+z)/21500)**.5*1),S5*1e6/12.5)); L14=4*np.pi*DL**2*S*1e-26*((1.4/(1+z)/nu)**a)/(1+z); print('   log L1.4 < %.2f, star births < %.0f per yr if radio from stars (Delvecchio-like q=2.2)'%(np.log10(L14),10**(np.log10(L14)+2.2+np.log10(3.75e12)-26.58+ -10+0)*1 if 0 else 1e-10*10**(2.2+np.log10(3.75e12)+np.log10(L14))/3.828e26))
M=1.8e11; R=8.5; G=4.30e-6; h=4.7; print('spin estimate, stars only plus gas 50%%: %.0f km/s; with dark matter about %.0f'%(np.sqrt(.5*1.5*M*G/R),np.sqrt((.5*1.5*M+.5*1.5*M*.5)*G/R)))
print('in line of sight (tilt 35): x %.2f'%np.sin(np.radians(35))); print('turn time at 8.5 kpc, 350 km/s: %.0f Myr'%(2*np.pi*8.5/350*977.8))
for zz in(2.2739,2.5665): print(zz,{n:round(l*(1+zz)/1e4,4) for n,l in dict(OII=3728.8,Hb=4862.7,OIII=5008.2,Ha=6564.6,NII=6585.3,CO32_GHz=0).items()},'CO(3-2) %.1f GHz CO(4-3) %.1f [CII] %.0f GHz'%(345.796/(1+zz),461.041/(1+zz),1900.537/(1+zz)))
for S in(50,200,500): L=S*1.26e41/10**(.4*.8*1.6*1.2) if 0 else S/5.5e-42*1; print('births',S,'H-alpha no dust %.1e, with AV 1.6 %.1e erg/s/cm2'%(L/(4*np.pi*(DL*100)**2),L/(4*np.pi*(DL*100)**2)*10**(-.4*1.6*.82)))
