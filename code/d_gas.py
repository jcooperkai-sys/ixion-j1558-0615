"""Cloud at z 2.2739: weak lines, metal content, speed width. Other clouds in carbon. Bar test in the disk."""
import io,contextlib; src=open('abs30.py').read().split("zz=np.arange")[0]; exec(src); z=2.2739
def N(l,f,W): return np.log10(1.13e20*W/(f*l**2))
for n,l,f in(('FeII2344',2344.21,.114),('FeII2374',2374.46,.0313),('FeII2382',2382.77,.32),('FeII2586',2586.65,.0691),('FeII2600',2600.17,.239),('FeII1608',1608.45,.0577),('SiII1526',1526.71,.133),('SiII1808',1808.01,.00208),('ZnII2026',2026.14,.501),('CrII2056',2056.26,.103),('AlIII1854',1854.72,.559),('MnII2576',2576.88,.361),('MgI2852',2852.96,1.83),('CI1656',1656.93,.149)):
    W,e=ew(l,z,4.); print(n,'EW %.2f +- %.2f'%(W,e),'log N > %.2f'%N(l,f,W) if W>3*e else 'log N < %.2f'%N(l,f,3*e))
W=ew(1526.71,z)[0]; print('metals from SiII1526 strength relation: %.2f dex (scatter about .25)'%(-.92+1.41*np.log10(W)))
for a,b,n,lo,hi in((1548.2,1550.77,'CIV',1.9,2.6),(1393.76,1402.77,'SiIV',2.3,2.6)):
    zz=np.arange(lo,hi,.0004); T=np.array([np.r_[ew(a,q,3),ew(b,q,3)] for q in zz]); s=np.minimum(T[:,0]/T[:,1],T[:,2]/T[:,3]); s=np.where(np.isfinite(s),s,-9); got=[]
    for i in np.argsort(-s):
        if all(abs(zz[i]-zz[j])>.008 for j in got): got.append(i)
        if len(got)==6: break
    print(n,[(round(zz[i],4),round(s[i],1),T[i,[0,2]].round(2).tolist()) for i in got])
x=np.array([2796.35,2600.17,2382.77,1670.79,1526.71]); V=np.arange(-600,601,40); P=np.zeros(len(V)); wt=0
for l in x:
    u=(w/(l*(1+z))-1)*299792; k=g&(abs(u)<700); dd=1-np.interp(V,u[k],G(F/np.where(c>0,c,1),1.)[k]); P+=dd/len(x)
P=P-np.median(np.r_[P[:5],P[-5:]]); q=P[(abs(V)<=360)]; vv=V[abs(V)<=360]; cu=np.cumsum(np.clip(q,0,None)); cu/=cu[-1]; print('stacked line profile',dict(zip(V.tolist(),P.round(2).tolist()))); print('speed width (5 to 95%%) about %.0f km/s before removing blur of about 70 to 100'%(np.interp(.95,cu,vv)-np.interp(.05,cu,vv)))
import pickle; d=pickle.load(open('gd/core.pkl','rb')); xx,yy,R0,m=d['xx'],d['yy'],d['R0'],d['m']; th=np.arctan2(yy,-xx)
for b in('F158','F184'):
    I=np.where(m,d['MAP'][b],d['MAP'][b][::-1,::-1]); print(b,'two-fold strength and angle by radius',[(round((r+1.5)*.055*8.22,1),round(float(abs((I*np.exp(-2j*th))[k].sum())/I[k].sum()*2),2),round(float(-np.degrees(np.angle((I*np.exp(-2j*th))[k].sum()))/2%180))) for r in range(5,20,3) for k in[(R0>=r)&(R0<r+3)]])
