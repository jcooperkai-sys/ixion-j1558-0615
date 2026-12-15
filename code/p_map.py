"""Paper version of the resolved maps."""
import os; os.environ['SPS_HOME']='x'
import pickle,numpy as np,json; from scipy.ndimage import gaussian_filter as GF,map_coordinates,maximum_filter; import sps30 as s; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
c=pickle.load(open('gd/core.pkl','rb')); B=list(c['MAP']); M={b:c['MAP'][b] for b in B}; xx,yy,R0,m=c['xx'],c['yy'],c['R0'],c['m']; kpc=8.22*.055; z=2.5665
sg=dict(F062=1.9,F087=1.8,F106=1.6,F129=1.4,F158=1.1,F184=.8); K={b:GF(M[b],sg[b]) for b in B}
n=5; ny=len(xx)//n; cut=lambda a:a[:ny*n,:ny*n].reshape(ny,n,ny,n).sum((1,3)); C={b:cut(K[b]) for b in B}; X=cut(xx.astype(float))/n**2; Y=cut(yy.astype(float))/n**2; R=np.hypot(X,Y-1); ms=np.full((ny,ny),np.nan); av=ms.copy(); bs=ms.copy(); ch=ms.copy()
for i in range(ny):
    for j in range(ny):
        f=np.array([C[b][i,j] for b in B]); e=np.array([c['ER'][b]*n*1.6 for b in B])
        if R[i,j]>42 or f[4]<3*e[4] or R[i,j]<7: continue
        e=np.hypot(e,.06*abs(f)); q,nn=s.fit(f,e,z); q=np.where((s.ag>=.2)[:,None],q,1e9); p=np.exp(-.5*(q-q.min())); ms[i,j]=np.log10((p*nn*s.ms[:,None]).sum()/p.sum()); av[i,j]=(p*s.AV[None]).sum()/p.sum(); bs[i,j]=np.log10((p*nn*s.sf[:,None]).sum()/p.sum()+1e-9); ch[i,j]=q.min()
ok=np.isfinite(ms); A=(n*kpc)**2; print('cells',ok.sum(),'cell %.2f kpc'%(n*kpc),'median chi2',np.median(ch[ok]).round(1)); print('sum of stars outside center log %.2f'%np.log10((10**ms[ok]).sum()))
for a,b in((7,14),(14,21),(21,28),(28,36)):
    k=ok&(R>=a)&(R<b); k2=k&(Y>-22) 
    if k.sum(): print('%.1f-%.1f kpc: stars log per kpc2 %.2f  dust AV %.2f +- %.2f  births per kpc2 log %.2f'%(a*kpc,b*kpc,np.log10((10**ms[k]).mean()/A),np.median(av[k]),av[k].std()/k.sum()**.5,np.log10((10**bs[k]).mean()/A)))
plt.rcParams.update({'font.size':8,'font.family':'serif','mathtext.fontset':'cm','pdf.fonttype':42})
n_=len(xx)//2*.055+.0275; ex=(n_,-n_,-n_,n_); Rr=np.where(R<31,1,np.nan); f,ax=plt.subplots(1,3,figsize=(7.2,2.5),gridspec_kw=dict(wspace=.42))
for a,(im,t,kw) in zip(ax,((np.arcsinh(GF(M['F158']+M['F184'],.8)/.01),'(a) F158+F184 (arcsinh)',dict(cmap='gray_r',vmin=-.2)),((ms-np.log10(A))*Rr,r'(b) $\log\,\Sigma_\star$ ($M_\odot$ kpc$^{-2}$)',dict(cmap='viridis',vmin=7.9,vmax=9.1)),(av*Rr,r'(c) $A_V$ (mag)',dict(cmap='cividis',vmin=.4,vmax=2.6)))): h=a.imshow(im,origin='lower',extent=ex if a is ax[0] else (n_,n_-ny*n*.055,-n_,-n_+ny*n*.055),**kw); plt.colorbar(h,ax=a,fraction=.046,pad=.03); a.set_xlim(2.9,-2.9); a.set_ylim(-2.9,2.9); a.set_title(t,fontsize=8); a.set_xlabel(r'$\Delta$R.A. (arcsec)')
ax[0].set_ylabel(r'$\Delta$decl. (arcsec)'); plt.savefig('paper/fig_maps.pdf',bbox_inches='tight',dpi=200); plt.savefig('paper/fig_maps.png',bbox_inches='tight',dpi=90)
