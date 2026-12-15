"""Distances of neighbors from calibrated colors and the count around the quasar."""
import os; os.environ['SPS_HOME']='x'; import numpy as np,sps30 as s,pandas as pd; from rc import xy
h=np.load('gd/hood.npz'); P,F,F9,er=h['P'],h['F'],h['F9'],h['er']; o='r01020_p_v01003001005001_239p06x40y55_f158'; qx,qy,_=xy(o,239.574758,6.250624); r=np.hypot(P[:,1]-qx,P[:,0]-qy)*.055; pa=np.c_[-(P[:,1]-qx),(P[:,0]-qy)]*.055
k=(F[:,4]>8*er[4])&(F[:,5]>5*er[5]); idx=np.where(k)[0]; Z=list(s.Zs)+[4.,5.]; 
for z in(4.,5.): s.GR[z]=s.grid(z)
wz=np.gradient(np.array(Z)); C2=np.zeros((len(idx),len(Z))); ML=C2.copy()
for a,i in enumerate(idx):
    e=np.hypot(er,.06*abs(F[i]))
    for b,z in enumerate(Z): c,n=s.fit(F[i],e,z); C2[a,b]=c.min(); u=np.unravel_index(c.argmin(),c.shape); ML[a,b]=np.log10(max(n[u]*s.ms[u[0]],1))
p=np.exp(-.5*(C2-C2.min(1)[:,None]))*wz; p/=p.sum(1)[:,None]; Z=np.array(Z); zb=Z[C2.argmin(1)]; w=p[:,(Z>=2.2)&(Z<=2.9)].sum(1); t=pd.DataFrame(dict(i=idx,r=r[idx],E=pa[idx,0],N=pa[idx,1],f158=F9[idx,4],ab=23.9-2.5*np.log10(np.maximum(F9[idx,4],1e-3)),jh=-2.5*np.log10(np.maximum(F[idx,3],1e-3)/F[idx,4]),yj=-2.5*np.log10(np.maximum(F[idx,2],1e-3)/F[idx,3]),zb=zb,w=w,chi=C2.min(1),m=ML[:,list(Z).index(2.5665)]+np.log10(np.maximum(F9[idx,4]/F[idx,4],1)))); t.to_csv('gd/hood.csv',index=False)
print(len(t)); near=pd.read_csv('gd/desi_near.csv')
for q in near.itertuples():
    x,y,_=xy(o,q.mean_fiber_ra,q.mean_fiber_dec); d=np.hypot(P[idx,1]-x,P[idx,0]-y)*.055; j=d.argmin(); print('known z %.3f %s'%(q.z,q.spectype),'sep %.2f'%d[j],'from quasar %.0f"'%t.r[j],'color z',t.zb[j],'AB %.1f'%t.ab[j],'chi',round(t.chi[j],1),'share at 2.2-2.9 %.2f'%t.w[j])
for mn,lab in((24.5,'AB<24.5'),(23.5,'AB<23.5'),(22.5,'AB<22.5')):
    g=t[(t.ab<mn)&(t.r>3)&(t.chi<15)]
    for lo in(.5,): 
        c=g[g.w>lo]; out=c[c.r>45]; A=(4.6*60-2*2.2)**2-np.pi*45**2; print(lab,'candidates',len(c),[(R,int((c.r<R).sum()),round(len(out)/A*np.pi*R*R,1)) for R in(10,20,30,45,60)])
m=t[(t.w>.5)&(t.m>10.6)&(t.ab<24)&(t.chi<15)].sort_values('r'); print(m.round(2).head(25).to_string()); print('inside 20"'); print(t[t.r<20].sort_values('r').round(2).to_string())
