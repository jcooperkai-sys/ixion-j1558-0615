"""Hydrogen in the cloud at z 2.2739: Voigt damping profile against the quasar 30 spectrum, with planted fakes."""
import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.special import wofz; from scipy.ndimage import gaussian_filter1d as G
d=np.load('cut/sp30.npz'); w,F,v=d['w'],d['F'],d['v']; z0=2.2739; zq=2.5665
def T(w,N,z,b=30.):
    l=w/(1+z); l0=1215.67e-8; c=2.998e10; f=.4164; ga=6.265e8; nu=c/(l*1e-8); n0=c/l0; D=b*1e5/l0; a=ga/4/np.pi/D; x=(nu-n0)/D; return np.exp(-10**N*.02654*f/np.sqrt(np.pi)/D*wofz(x+1j*a).real*1.0)
def reg(a,b): k=(w>a)&(w<b)&(v>0); m=(F*v)[k].sum()/v[k].sum(); return m,v[k].sum()**-.5
for a in range(3650,4180,20): print(a,'%.2f +- %.2f'%reg(a,a+20),end=' | ')
print()
# forest level measured in nearby windows away from the cloud, rest 1050-1180
for dN in(0,): 
    q=(w>3750)&(w<4190)&(v>0); side=q&(abs(w-1215.67*(1+z0))>45)
    lev=(F*v)[side].sum()/v[side].sum(); print('mean level beside',lev.round(3),'rms scatter in 4 A bins')
    n=5; B=lambda a:a[:len(a)//n*n].reshape(-1,n); W=B(w[q]).mean(1); V=B(v[q]).sum(1); X=(B((F*v)[q]).sum(1))/V; far=abs(W-1215.67*(1+z0))>45; sf=np.sqrt(max((X[far]-lev).var()-np.mean(1/V[far]),0)); print('forest scatter',sf.round(3))
    def fit(X,z=z0):
        o=[]
        for N in np.arange(18.5,22.6,.1):
            m=T(W,N,z); s2=1/V+(sf*m)**2; A=(m*X/s2).sum()/(m*m/s2).sum(); o.append((((X-A*m)**2/s2+np.log(s2)).sum(),N,A))
        return np.array(o)
    o=fit(X); c=o[:,0]-o[:,0].min(); print('best logN %.1f'%o[c.argmin(),1],'level %.2f'%o[c.argmin(),2],'allowed (dchi2<4)',o[c<4,1].min().round(1),o[c<4,1].max().round(1)); print([(round(a,1),round(b,1)) for a,b in zip(o[:,1],c)][::3])
    rng=np.random.default_rng(1)
    for N in(19.5,20.3,21,21.5,22):
        r=[]
        for _ in range(60):
            zz=z0; i=rng.integers(0,far.sum(),len(W)); Y=(X[far][i]-0)*T(W,N,zz)+rng.normal(size=len(W))/V**.5*.5; oo=fit(Y); r.append(oo[oo[:,0].argmin(),1])
        print('planted',N,'found',np.percentile(r,[16,50,84]).round(2))
f,a=plt.subplots(figsize=(14,5)); g=v>0; a.plot(w,G(F*v,2)/np.maximum(G(v,2),1e-9),'k',lw=.7); a.plot(w[g],G(v,2)[g]**-.5/2.6,'r',lw=.5)
for N in(20.3,21,21.7): a.plot(w,lev*T(w,N,z0),label=str(N))
a.legend(); a.set_xlim(3600,4300); a.set_ylim(-1,3); a.axvline(1215.67*(1+z0),ls=':'); plt.savefig('sheets/dla30.png',dpi=75)
