"""MgII / CaII strength at every possible foreground redshift, and fake-line recovery."""
import io,contextlib; exec(open('abs30.py').read().split("zz=np.arange")[0])
def both(z,a,b):
    x=ew(a,z,4); y=ew(b,z,4); return x,y
for nm,(a,b),lo,hi in(('MgII',(2796.35,2803.53),.33,2.49),('CaII',(3934.78,3969.59),0.02,1.45)):
    zz=np.arange(lo,hi,.0006); T=np.array([np.r_[ew(a,z),ew(b,z)] for z in zz]); ok=np.isfinite(T).all(1)&(T[:,1]<1); sn=np.minimum(T[:,0]/T[:,1],T[:,2]/T[:,3]); o=np.argsort(-np.where(ok,sn,-9)); got=[]
    for i in o:
        if all(abs(zz[i]-zz[j])>.01 for j in got): got.append(i)
        if len(got)==6: break
    print(nm,'best',[(round(zz[i],4),round(sn[i],1),'EW %.2f %.2f'%(T[i,0],T[i,2])) for i in got]); 
    for l,h in((lo,.5),(.5,.8),(.8,1.2),(1.2,1.6),(1.6,2.0),(2.0,2.49)):
        q=(zz>l)&(zz<h); 
        if q.any(): print('   z %.2f-%.2f median 3-sigma limit on first line %.2f A, covered %.0f%%'%(l,h,3*np.nanmedian(T[q,1]),100*ok[q].mean()))
# quasar lines
from scipy.optimize import curve_fit
z=2.5665; q=(w>5250)&(w<5800)&g&(abs(w-5470)>8)&(abs(w-5578)>6); f=lambda x,a,b,A1,m,s,A2,s2:a+b*(x-5500)/100+A1*np.exp(-.5*((x-m)/s)**2)+A2*np.exp(-.5*((x-m)/s2)**2); po,_=curve_fit(f,w[q],F[q],p0=[.6,0,.5,5520,20,.3,60],sigma=v[q]**-.5,maxfev=20000); X=np.linspace(5300,5750,9000); y=f(X,*po)-po[0]-po[1]*(X-5500)/100; hm=X[y>y.max()/2]; fw=(hm[-1]-hm[0])/po[3]*299792; print('CIV peak',po[3].round(1),'z',po[3]/1549.06-1,'FWHM km/s',round(fw))
c1350=np.median(F[(w>1340*3.5665)&(w<1370*3.5665)&g]); DL=21270*3.086e24; L=4*np.pi*DL**2*c1350*1e-17*1350*3.5665; print('1350 flux',c1350,'L1350 %.2e'%L,'logMBH (CIV, VP06) %.2f +- 0.4'%(6.66+.53*np.log10(L/1e44)+2*np.log10(fw/1e3)),'Lbol %.1e'%(3.8*L))
