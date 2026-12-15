"""Rough distance from colors: nonneg mix of 12 EAZY galaxy templates plus hot-dust power laws for the black hole. 10 percent floor."""
import numpy as np,pandas as pd,glob,os,sys
from scipy.optimize import nnls
T=[np.loadtxt(f)[:,:2] for f in sorted(glob.glob('tpl/f0*.dat'))]; LG=np.exp(np.linspace(np.log(.05),np.log(60),6000))
def fn(t): w,f=t[:,0]/1e4,t[:,1]*(t[:,0]/1e4)**2; return np.interp(LG,w,f,left=0,right=0)
def bb(T): x=14388/(LG*T); return 1/LG**3/np.expm1(np.minimum(x,600))
def ext(a): k=np.interp(1/LG,[0,.3,.5,.8,1.25,1.8,2.5,3.3,5,10,20],[0,.02,.05,.114,.282,.48,.75,1,1.6,2.6,3]); return 10**(-.4*a*k)
Q=LG**.5*(LG>.1216)
M=[fn(t) for t in T]; A=[bb(1400)*(LG>.3),bb(900)*(LG>.3),bb(500)*(LG>.3),bb(250)]+[Q*ext(a) for a in(0,1,3,6)]; H=[m*ext(a) for m in M for a in(1.,2.5)]
S=np.array([m/np.median(m[(LG>.4)&(LG<2)]+1e-99) if m[(LG>.4)&(LG<2)].max()>0 else m for m in M+H+A]); S=S/np.array([s[(LG>.3)&(LG<4)].max() for s in S])[:,None]
Z=np.exp(np.arange(np.log(1.05),np.log(7),.015))-1; U=3.631
def igm(z,l): return np.where(l<.1216*(1+z),np.exp(-.0036*(l/.1216)**3.46),1)
def model(z,bands): 
    l=LG*(1+z); X=S*igm(z,l); return np.array([[np.interp(np.linspace(a,b,15),l,s).mean() for s in X] for a,b in bands])
BW=dict(g=(.41,.54),r=(.57,.71),i=(.70,.85),z=(.85,1.0),F062=(.50,.74),F087=(.77,.97),F106=(.94,1.18),F129=(1.14,1.43),F158=(1.39,1.76),F184=(1.69,1.99),F213=(1.96,2.29),F146=(.95,1.98),W1=(2.8,3.85),W2=(4.05,5.2),W3=(8,16),W4=(20,24))
def fit(P,spx=None,name='',floor=.1):
    b=[BW[k] for k in P]; f=[v[0] for v in P.values()]; e=[np.hypot(v[1],floor*abs(v[0])) for v in P.values()]
    if spx:
        d=pd.read_csv(f'spx/{spx}.csv'); d=d[(d.chi<2.5)&(d.wl>.76)]; d['b']=(np.log(d.wl/.7)/.06).astype(int)
        for _,g in d.groupby('b'):
            k=abs(g.f-g.f.median())<4*np.hypot(g.e,1.48*(g.f-g.f.median()).abs().median()); g=g[k]; w=1/g.e**2; m=(g.f*w).sum()/w.sum(); s=w.sum()**-.5*max(1,(((g.f-m)/g.e)**2).sum()/max(len(g)-1,1))**.5; b.append((g.wl.min()-.01,g.wl.max()+.01)); f.append(m); e.append(np.hypot(s,.05*m))
    f,e=np.array(f),np.array(e); c=[]; X=[]
    for z in Z: a,n=nnls(model(z,b)/e[:,None],f/e); c.append(n*n); X.append(a)
    c=np.array(c); p=np.exp(-.5*(c-c.min())); q=np.cumsum(p)/p.sum(); i=c.argmin(); print(name,'points',len(f),'best z %.2f chi2 %.1f'%(Z[i],c[i]),'16-50-84%%: %s  2.5-97.5%%: %s'%(np.interp([.16,.5,.84],q,Z).round(2),np.interp([.025,.975],q,Z).round(2))); return c,X,b,f,e
u=lambda f,iv:(f*U,U/iv**.5)
if __name__=='__main__':
    inf=dict(g=u(.62134,1853),r=u(1.25,4915),i=u(2.8996,696),z=u(4.783,360),W1=u(23.6,3),W2=u(21.2,.633)); fit(inf,None,'Infinity (true 1.14)')
    if os.path.exists('spx/inf.csv'): fit(inf,'inf','Infinity + SPHEREx')
