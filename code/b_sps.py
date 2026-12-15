import os; os.environ['SPS_HOME']='x'
import pickle,numpy as np; import sps30 as s
c=pickle.load(open('gd/core.pkl','rb')); out={}
for nm in('D','R'):
    f=np.array([v[0] for v in c[nm].values()]); e0=np.array([v[1] for v in c[nm].values()])
    for fl in(.04,.08):
        e=np.hypot(e0,fl*f); X={z:s.fit(f,e,z)[0].min() for z in s.Zs}; print(nm,fl,{float(z):round(float(v),1) for z,v in X.items()}); L={z:np.exp(-.5*s.fit(f,e,z)[0]).sum()/s.GR[z][1].sum() for z in(2.2739,2.5665)}; print('   odds 2.5665:2.2739 %.2f'%(L[2.5665]/L[2.2739]))
for z in(2.2739,2.5665):
    f=np.array([v[0] for v in c['D'].values()]); e=np.hypot([v[1] for v in c['D'].values()],.05*f); X,n=s.fit(f,e,z); 
    for lab,ok in(('all',np.ones(len(s.G),bool)),('at least 0.3 Gyr old',s.ag>=.3)):
        Y=np.where(ok[:,None],X,1e9); p=np.exp(-.5*(Y-Y.min())); g=lambda v:s.wq((v if v.shape==Y.shape else v[:,None]*np.ones(Y.shape)).ravel(),p.ravel()); print('z',z,lab,'chi2 %.1f'%Y.min(),'log stars',g(np.log10(n*s.ms[:,None])).round(2),'births/yr',g(n*s.sf[:,None]).round(0),'mean age',g(s.mwa).round(2),'AV',g(np.ones(len(s.G))[:,None]*s.AV[None]).round(1))
