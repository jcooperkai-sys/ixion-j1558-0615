"""Long-wavelength check: predicted 3.4 and 4.6 micron starlight against WISE; star mass with and without WISE. Alternative hypotheses scored."""
import os; os.environ['SPS_HOME']='x'; import numpy as np,sps30 as s
from astropy.cosmology import Planck18 as C
f=np.array([1.89,3.65,4.85,8.90,15.37,19.52]); e0=np.array([.1,.13,.14,.14,.14,.15])/.73; Wl,Wh=(2.85,3.8),(4.05,5.2)
def band(z,a,b): q=np.linspace(a,b,25)/(1+z); DL=C.luminosity_distance(z).to('cm').value; x=np.array([np.interp(y,s.lam,np.arange(len(s.lam))) for y in q]); i=x.astype(int); u=x-i; return (np.einsum('gl,al->ga',s.SP[:,i]*(1-u)+s.SP[:,i+1]*u,10**(-.4*s.AV[:,None]*np.interp(q,s.lam,s.kc)))/25)*3.828e33*(1+z)/(4*np.pi*DL**2)*1e29
qs=5.9; print('quasar now at 2.15 um 6.04 uJy; expected at 3.4 um x1.3, at 4.6 um x2.4 from mean quasar shape')
for z in(2.2739,2.5665):
    w1,w2=band(z,*Wl),band(z,*Wh); c,n=s.fit(f,np.hypot(e0,.05*f),z)
    for lab in('Roman only','with WISE'):
        for mn in(0,.3):
            cc=np.where((s.ag>=mn)[:,None],c,1e9)
            if lab=='with WISE':
                best=np.full(c.shape,1e9)
                for v in np.arange(.8,2.7,.2): best=np.minimum(best,((n*w1+6.04*1.3*v-38.5)/5)**2+((n*w2+6.04*2.4*v-67)/11)**2+((v-1.6)/.5)**2)
                cc=cc+best
            p=np.exp(-.5*(cc-cc.min())); g=lambda v:s.wq((v if v.shape==c.shape else v[:,None]*np.ones(c.shape)).ravel(),p.ravel()); print(z,lab,'age>=',mn,'chi2 %.1f'%cc.min(),'log stars',g(np.log10(n*s.ms[:,None])).round(2),'births',g(n*s.sf[:,None]).round(0),'AV',g(np.ones((len(s.G),1))*s.AV[None]).round(1),'stars at 3.4',g(n*w1).round(1),'at 4.6',g(n*w2).round(1),'age',g(s.mwa).round(2))
