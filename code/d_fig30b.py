"""Study figure: winding pattern, light profile, distance from colors."""
import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from sps30 import fit,D,E0,Zs
f,ax=plt.subplots(1,3,figsize=(17,5)); r=np.array([.55,.71,.88,1.04,1.21,1.38,1.54,1.71]); 
for l,a,c,m in(('F158',[9,-3,22,38,55,72,70,64],'#2a78d6','o'),('F184',[1,9,24,33,47,71,74,80],'#eb6834','s')): ax[0].plot(r*8.22,a,marker=m,c=c,lw=2,ms=8,label=l)
ax[0].legend(frameon=False,title='two separate filters'); ax[0].set_xlabel('distance from center (kpc)'); ax[0].set_ylabel('angle of the two-armed pattern (deg)'); ax[0].set_title('The arms wind outward')
R=np.array([.58,.85,1.13,1.40,1.68,1.95,2.23]); v=np.array([1.751,1.372,1.086,.711,.445,.226,.107]); e=np.array([.024,.020,.017,.016,.015,.014,.013]); v,e=v/.734,e/.734; ax[1].errorbar(R*8.22,v,e,marker='o',c='#2a78d6',lw=2,ms=8); ax[1].set_yscale('log'); ax[1].set_yticks([.1,.2,.5,1,2],['0.1','0.2','0.5','1','2']); ax[1].set_xlabel('distance from center (kpc)'); ax[1].set_ylabel('F158 light (microjansky per sq arcsec)'); ax[1].set_title('Light fades outward like a disk')
F=np.array([1.89,3.65,4.85,8.90,15.37,19.52]); E0=np.array(E0)/.73; c=[fit(F,np.hypot(E0,.05*F),z)[0].min() for z in Zs]; ax[2].plot(Zs,c,marker='o',c='#2a78d6',lw=2,ms=7); ax[2].axvline(2.2739,c='#eb6834',ls='--',lw=1.5); ax[2].axvline(2.5665,c='#1baf7a',ls='--',lw=1.5); ax[2].text(2.24,38,'gas cloud',rotation=90,ha='right',va='top',fontsize=10); ax[2].text(2.6,38,'quasar',rotation=90,ha='left',va='top',fontsize=10); ax[2].set_xlabel('redshift tried (higher is farther)'); ax[2].set_ylabel('misfit (lower is better)'); ax[2].set_title('Colors argue against a nearby galaxy')
for a in ax: [a.spines[s].set_visible(False) for s in('top','right')]; a.grid(alpha=.2)
plt.tight_layout(); plt.savefig('giant-disk-study.png',dpi=80)
