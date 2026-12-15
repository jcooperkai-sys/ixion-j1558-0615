"""Plot DESI spectra and measure the main lines, one width and one shift per object."""
import numpy as np,sys; from scipy.ndimage import gaussian_filter1d,median_filter; from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
L=dict(NeV=3426.9,OII=3728.5,Hg=4341.7,HeII=4687,Hb=4862.7,O3a=4960.3,O3b=5008.2,OI=6302,N2a=6549.9,Ha=6564.6,N2b=6585.3,S2a=6718.3,S2b=6732.7)
def fit(w,f,iv,z):
    x=w/(1+z); out={}; sh=None
    for grp in (('Hb','O3a','O3b'),('N2a','Ha','N2b'),('OII',),('S2a','S2b'),('NeV',),('OI',)):
        c=[L[k] for k in grp]; m=(x>min(c)-70)&(x<max(c)+70)&(iv>0)
        if m.sum()<60: continue
        X,F,E=x[m],f[m],iv[m]**-.5
        def mod(p,ret=False):
            s=np.hypot(p[1]/2.998e5,.45*1/5000)*np.array(c); A=[np.exp(-.5*((X-ci*(1+p[0]/2.998e5))/si)**2)/si/2.5066 for ci,si in zip(c,s)]+[np.ones(len(X)),(X-X.mean())/50,((X-X.mean())/50)**2]
            if 'O3a' in grp: A[2]=A[2]+A[1]/2.98; del A[1]
            if 'N2a' in grp: A[2]=A[2]+A[0]/2.96; del A[0]
            A=np.array(A).T; N=np.linalg.lstsq(A/E[:,None],F/E,rcond=None); C=np.linalg.inv((A/E[:,None]).T@(A/E[:,None])); return (A@N[0]-F)/E if not ret else (N[0],C**.5 if False else np.sqrt(np.diag(C)))
        b=None
        for v0 in(-200,0,200):
            for s0 in(100,300): 
                o=least_squares(mod,[v0,s0],bounds=([-600,30],[600,900])); b=o if b is None or o.cost<b.cost else b
        a,e=mod(b.x,True); names=[k for k in grp if k not in('O3a','N2a')]
        for k,ai,ei in zip(names,a,e): out[k]=(round(ai,2),round(ei,2))
        out['v,s '+grp[0]]=tuple(b.x.round(0)); out['chi '+grp[0]]=round(2*b.cost/m.sum(),2)
    return out
if __name__=='__main__':
    S=np.load(sys.argv[1]); K=[k for k in S.files if not k.endswith('_b')]; fg,ax=plt.subplots(len(K),1,figsize=(17,3.1*len(K)),squeeze=False)
    for a,k in zip(ax[:,0],K):
        w,f,iv,z=S[k]; z=z[0]; x=w/(1+z); s=gaussian_filter1d(f*(iv>0),3); a.plot(x,s,lw=.6,c='k'); a.set_ylim(*np.percentile(s,[.3,99.7])*np.array([1,1.25])); a.set_title(f'{k} z={z:.4f}',loc='left'); a.set_xlim(x.min(),x.max())
        for n,c in L.items():
            if x.min()<c<x.max(): a.axvline(c,c='r',lw=.4); a.text(c,a.get_ylim()[1],n,fontsize=7,color='r')
        print(k,round(z,4),fit(w,f,iv,z) if z<1.5 else '')
    plt.tight_layout(); plt.savefig(sys.argv[2],dpi=70)
