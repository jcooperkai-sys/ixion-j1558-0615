"""Stars of the giant disk: delayed star birth plus dust, age limited by the universe, redshift free or fixed. Roman bands as boxes. Control: planted galaxies."""
import numpy as np,pickle,os; from astropy.cosmology import Planck18 as C
B=dict(F062=(.50,.74),F087=(.77,.97),F106=(.94,1.18),F129=(1.14,1.43),F158=(1.39,1.76),F184=(1.69,1.99)); D={'total':[1.47,2.68,3.83,6.6,11.69,14.42],'ring':[1.28,2.63,3.39,5.93,10.22,12.93]}; E0=[.1,.13,.14,.14,.14,.15]
F='cut/sps30.pkl'; Zs=np.r_[.2,.33,.5,.62,.8,1,1.2,1.5,1.8,2,2.1,2.2,2.2739,2.35,2.45,2.5665,2.7,2.85,3,3.3]
if not os.path.exists(F):
    import fsps; sp=fsps.StellarPopulation(zcontinuous=1,sfh=4,imf_type=1,dust_type=2,add_neb_emission=True,logzsol=0.); G=[]
    for mz in(-.5,0.,.2):
        sp.params['logzsol']=mz; sp.params['gas_logz']=mz
        for tau in(.1,.3,1,3,10):
            for age in(.1,.2,.35,.6,1,1.5,2,2.5,3.2,4.5,7,10):
                sp.params['tau']=tau; sp.params['dust2']=0.; w,f=sp.get_spectrum(tage=age,peraa=False); G.append((mz,tau,age,f*1,float(sp.stellar_mass),float(sp.sfr)))
    pickle.dump((w,G),open(F,'wb')); print('built',len(G))
w,G=pickle.load(open(F,'rb')); lam=w/1e4; k=np.interp(1/lam,[0,.3,.5,.8,1.25,1.8,2.5,3.3,5,10,20],[0,.02,.05,.114,.282,.48,.75,1,1.6,2.6,3]); kc=np.where(lam<.63,2.659*(-2.156+1.509/lam-.198/lam**2+.011/lam**3)+4.05,2.659*(-1.857+1.04/lam)+4.05)/4.05; kc=np.clip(kc,0,6); AV=np.arange(0,4.1,.2); pars=[]; SP=np.array([g[3] for g in G]); EX=10**(-.4*AV[:,None]*kc)
def grid(z):
    al=C.age(z).value; ok=np.array([g[2]<=al-.1 for g in G]); DL=C.luminosity_distance(z).to('cm').value; igm=np.where(lam<.1216,np.exp(-.0036*(lam*(1+z)/.1216)**3.46),1); M=[]
    for a,b in B.values(): q=np.linspace(a,b,25)/(1+z); W=np.array([np.interp(x,lam,np.arange(len(lam))) for x in q]); i=W.astype(int); u=W-i; s=SP*igm; M.append(np.einsum('gl,al->ga',s[:,i]*(1-u)+s[:,i+1]*u,10**(-.4*AV[:,None]*np.interp(q,lam,kc)))/25)
    return np.array(M).transpose(1,2,0)*3.828e33*(1+z)/(4*np.pi*DL**2)*1e29,ok
GR={z:grid(z) for z in Zs}; ms=np.array([g[4] for g in G]); sf=np.array([g[5] for g in G]); ag=np.array([g[2] for g in G]); ta=np.array([g[1] for g in G]); u=lambda a,t:t*(1-(1+a/t)*np.exp(-a/t)); mwa=np.array([a-(np.trapz(x*x*np.exp(-x/t),x)/np.trapz(x*np.exp(-x/t),x)) for a,t in zip(ag,ta) for x in[np.linspace(1e-4,a,400)]])
def fit(f,e,z):
    M,ok=GR[z]; n=(M*f/e**2).sum(2)/(M**2/e**2).sum(2); c=(((n[...,None]*M-f)/e)**2).sum(2); c[~ok]=1e9; return c,n
def wq(v,p): i=np.argsort(v); q=np.cumsum(p[i]); return np.interp([.16,.5,.84],q/q[-1],v[i])
if __name__=='__main__':
    for nm,f in D.items():
        f=np.array(f)
        for fl in(.05,.1):
            e=np.hypot(E0,fl*f); print(nm,'floor',fl,'best chi2 by redshift',{float(z):round(float(fit(f,e,z)[0].min()),1) for z in Zs}); L={z:np.exp(-.5*fit(f,e,z)[0]).sum()/GR[z][1].sum() for z in Zs}; print('   fit quality ratio, 2.5665 over 2.2739: %.2f'%(L[2.5665]/L[2.2739]))
        for z in(2.2739,2.5665):
            e=np.hypot(E0,.05*f); c,n=fit(f,e,z); p=np.exp(-.5*(c-c.min())); g=lambda v:wq((np.broadcast_to(v,c.shape) if v.shape==c.shape else v[:,None]*np.ones(c.shape)).ravel(),p.ravel()); print('  z',z,'log stars',g(np.log10(n*ms[:,None])).round(2),'star birth',g(n*sf[:,None]).round(0),'mean age Gyr',g(mwa).round(2),'dust AV',g(np.ones(len(G))[:,None]*AV[None]).round(1),'universe age',round(C.age(z).value,2))
    rng=np.random.default_rng(1)
    for zt in(2.2739,2.5665):
        M,ok=GR[zt]; r=[]
        for _ in range(200):
            f0=np.array(D['total']); e=np.hypot(E0,.05*f0); c,n=fit(f0,e,zt); p=np.exp(-.5*(c-c.min())).ravel(); i=rng.choice(len(p),p=p/p.sum()); a,b=np.unravel_index(i,c.shape); f=M[a,b]*n[a,b]+rng.normal(size=6)*e; r.append(fit(f,e,2.5665)[0].min()-fit(f,e,2.2739)[0].min())
        print('planted at',zt,'chi2 difference (2.57 minus 2.27) 16-50-84%',np.percentile(r,[16,50,84]).round(1))
