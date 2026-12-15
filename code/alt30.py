"""Could the disk be a nearby dusty galaxy in front? Quasar color limits the dust; disk color without dust; rest light and mass."""
import pickle,numpy as np; from scipy.optimize import nnls; import photoz as p
P,Q,g0=pickle.load(open('cut/disk30.pkl','rb')); b=[p.BW[k] for k in P]; f=np.array([v[0] for v in P.values()]); e=np.hypot([v[1] for v in P.values()],.05*f); bl=[.62,.87,1.06,1.29,1.58,1.84]; q=np.array([v[0] for v in Q.values()])
print('quasar uJy',dict(zip(P,q.round(2))),'disk/quasar',(f/q).round(2))
k=lambda l:np.interp(1/l,[0,.3,.5,.8,1.25,1.8,2.5,3.3,5,10,20],[0,.02,.05,.114,.282,.48,.75,1,1.6,2.6,3])
names=['t%d'%i for i in range(1,13)]
def grid(mult,lab):
    S0=p.S; n=len(p.M); c=[]
    p.S=S0[:n]
    for z in p.Z:
        X=p.model(z,b); a,r=nnls(X/e[:,None],f/e); c.append(r*r)
    p.S=S0; c=np.array(c); print(lab,'best z %.2f %.1f'%(p.Z[c.argmin()],c.min()),{zz:round(float(np.interp(zz,p.Z,c)),1) for zz in(.16,.25,.33,.4,.5,.8,1.2,1.6,2,2.274,2.4,2.567,2.8,3.2)})
grid(1,'templates only')
qs=.44; 
for z in(.16,.33,.8,1.5):
    A=[]
    for a in np.arange(0,4,.05):
        m=(np.array(bl)/3.5665)**qs*10**(-.4*a*np.array([k(l/(1+z)) for l in bl])); s=(q*m/(.12*q)**2).sum()/((m/(.12*q))**2).sum(); A.append((((q-s*m)/(.12*q))**2).sum())
    A=np.array(A); g=np.arange(0,4,.05); ok=g[A<A.min()+4]; print('dust seen by the quasar if a screen at z',z,'A_V best %.2f, 2-sigma max %.2f'%(g[A.argmin()],ok.max()),'chi2',A.min().round(1))
for z in(.33,):
    X0=p.S[:len(p.M)]; 
    for a in(0,.3,.6,1,1.5,2,3):
        E=p.ext(a); s=p.S; p.S=np.array([x*E for x in X0]); X=p.model(z,b); p.S=s; _,r=nnls(X/e[:,None],f/e); print('z',z,'extra dust A_V',a,'chi2',round(r*r,1))
