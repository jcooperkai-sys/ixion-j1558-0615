"""Figure for the quasar in a giant disk."""
import numpy as np,pickle,io,contextlib,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
with contextlib.redirect_stdout(io.StringIO()): exec(open('disk30.py').read().split("v0=[60")[0])
P,Q,g0=pickle.load(open('cut/disk30.pkl','rb')); T=85; OL=dict(extent=(T*.055,-T*.055,-T*.055,T*.055),origin='lower')
def st(b): k=S[b]-np.median(S[b]); return gaussian_filter(k,.9)[H-T:H+T+1,H-T:H+T+1]
n=lambda k,h:np.clip(np.arcsinh(np.clip(k,0,None)/h*8)/np.arcsinh(8),0,1); rgb=np.dstack([n((st('F184')+st('F158'))/2,.22),n((st('F129')+st('F106'))/2,.13),n((st('F087')+st('F062'))/2,.09)])
cc=pickle.load(open('gd/core.pkl','rb')); P0,Q0=cc['D'],cc['Q']; f=plt.figure(figsize=(18,11)); ax=[f.add_subplot(2,3,i) for i in(1,2,3)]+[f.add_subplot(2,1,2)]
ax[0].imshow(rgb,**OL); ax[0].set_title('Roman color, north up')
c,sky,p=base['F158']; q=c-pt(Q['F158'][0]/A,g0[8],g0[9],p); ax[1].imshow(np.arcsinh(gaussian_filter(q,.9)/sky*1.3),extent=(N*.055,-N*.055,-N*.055,N*.055),origin='lower',cmap='gray_r',vmin=-.6,vmax=3.6); ax[1].set_title('Quasar light removed (F158)')
for a in ax[:2]: a.set_xlim(3.8,-3.8); a.set_ylim(-3.8,3.8); a.set_xlabel('arcsec east'); a.set_ylabel('arcsec north'); co='w' if a is ax[0] else 'k'; a.plot([3.3,3.3-10/8.22],[-3.4]*2,c=co,lw=2); a.text(3.3-5/8.22,-3.25,'10 kpc',color=co,ha='center',fontsize=10)
ax[1].annotate('quasar was here',(0,0),(-.6,3.2),fontsize=10,arrowprops=dict(arrowstyle='-',lw=.8)); ax[1].annotate('thin streaks,\nprobably other galaxies',(1.1,-2.2),(3.6,1.9),fontsize=10,arrowprops=dict(arrowstyle='-',lw=.8))
x=[.62,.87,1.06,1.29,1.58,1.84]; ax[2].errorbar(x,[P0[b][0] for b in S.files],[P0[b][1] for b in S.files],marker='o',c='#eb6834',lw=2,ms=8); ax[2].plot(x,[Q0[b][0] for b in S.files],marker='s',c='#2a78d6',lw=2,ms=8); ax[2].text(1.42,13.5,'disk',ha='right',fontsize=12); ax[2].text(1.6,3.9,'quasar',fontsize=12); ax[2].set_ylim(0,22); ax[2].set_xlabel('wavelength (micron)'); ax[2].set_ylabel('brightness (microjansky)'); ax[2].set_title('The disk is red, the quasar is not')
d=np.load('cut/sp30.npz'); from scipy.ndimage import gaussian_filter1d as GG; w,F,v=d['w'],d['F'],d['v']; s=GG(F*v,2)/np.maximum(GG(v,2),1e-9); k=(w>4000)&(w<9300); a=ax[3]; a.plot(w[k],s[k],c='#333333',lw=.7); a.set_ylim(0,3.1); a.set_xlim(4000,9300)
for l,t in((1215.67,'hydrogen'),(1549,'carbon IV'),(1908.7,'carbon III]')): a.text(l*3.5665,{1215.67:2.85,1549:1.65,1908.7:1.05}[l],t+'\n(quasar)',ha='center',va='center',color='#2a78d6',fontsize=10)
for l in(1334.5,1526.7,1670.8,2344.2,2382.8,2600.2,2796.4,2803.5): a.plot([l*3.2739]*2,[.0,.09],c='#eb6834',lw=2)
a.text(8900,.95,'orange ticks: gas cloud\nin front, z = 2.274',color='#b34a1c',ha='center',fontsize=10); a.set_xlabel('wavelength (angstrom)'); a.set_ylabel('flux (1e-17 erg/s/cm2/A)'); a.set_title('DESI DR1 spectrum of the quasar, z = 2.57')
for a in ax[2:]: [a.spines[s].set_visible(False) for s in('top','right')]
plt.tight_layout(); plt.savefig('giant-disk-quasar.png',dpi=75)
