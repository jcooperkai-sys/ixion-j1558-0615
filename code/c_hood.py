"""Galaxies within 2.3' of the quasar: detect, calibrated colors, template distances, overdensity and look-alikes."""
import numpy as np,json,glob,pandas as pd; from scipy.ndimage import gaussian_filter as GF,label,maximum_filter,uniform_filter,median_filter,zoom,find_objects,maximum_position
from scipy.optimize import nnls
B=['F062','F087','F106','F129','F158','F184']; S=json.load(open('gd/scale.json')); W=dict(zip(B,[.617,.869,1.06,1.293,1.577,1.842])); sg=dict(F062=2.0,F087=1.9,F106=1.8,F129=1.6,F158=1.2,F184=.9)
D={}
for b in B:
    a=np.array(np.load(f'gd/full_{b}.npy')); bad=~np.isfinite(a)|(a==0); a[bad]=np.nan; g=a.reshape(50,100,50,100); bk=np.nanpercentile(g,40,axis=(1,3)); bk=np.where(np.isfinite(bk),bk,np.nanmedian(bk)); bk=median_filter(bk,5); a=a-zoom(bk,100,order=1); a[bad]=0; D[b]=GF(a,sg[b])*.0711/S[b][0]
det=D['F158']/np.median(abs(D['F158'][::5,::5]))/1.48+D['F184']/np.median(abs(D['F184'][::5,::5]))/1.48+D['F129']/np.median(abs(D['F129'][::5,::5]))/1.48; s=GF(det,2); n=1.48*np.median(abs(s[::5,::5]-np.median(s[::5,::5]))); s=(s-np.median(s[::5,::5]))/n
pk=(s==maximum_filter(s,9))&(s>8); P=np.argwhere(pk); P=P[(P>40).all(1)&(P<4960).all(1)]; print('objects',len(P))
def aps(r,ro=(14,20)):
    G=np.mgrid[-20:21,-20:21]; rr=np.hypot(*G); k=rr<r; rg=(rr>ro[0])&(rr<ro[1]); out=np.empty((len(P),6))
    for i,(y,x) in enumerate(P):
        for j,b in enumerate(B): t=D[b][y-20:y+21,x-20:x+21]; out[i,j]=(t[k]-np.median(t[rg])).sum()
    return out
F=aps(6); rng=np.random.default_rng(1); P0=P; P=rng.integers(40,4960,(4000,2)); E=aps(6); er=1.48*np.median(abs(E-np.median(E,0)),0); P=P0; print('noise uJy',er.round(3)); F9=aps(13)
np.savez('gd/hood.npz',P=P,F=F,F9=F9,er=er); print('limits ok')
