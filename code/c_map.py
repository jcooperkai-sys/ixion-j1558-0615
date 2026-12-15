"""Resolved colors, star mass and dust maps of the disk; clumps; standard shape numbers; spiral pitch."""
import os; os.environ['SPS_HOME']='x'
import pickle,numpy as np,json; from scipy.ndimage import gaussian_filter as GF,map_coordinates,maximum_filter; import sps30 as s; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
c=pickle.load(open('gd/core.pkl','rb')); B=list(c['MAP']); M={b:c['MAP'][b] for b in B}; xx,yy,R0,m=c['xx'],c['yy'],c['R0'],c['m']; kpc=8.22*.055; z=2.5665
sg=dict(F062=1.9,F087=1.8,F106=1.6,F129=1.4,F158=1.1,F184=.8); K={b:GF(M[b],sg[b]) for b in B}
n=5; ny=len(xx)//n; cut=lambda a:a[:ny*n,:ny*n].reshape(ny,n,ny,n).sum((1,3)); C={b:cut(K[b]) for b in B}; X=cut(xx.astype(float))/n**2; Y=cut(yy.astype(float))/n**2; R=np.hypot(X,Y-1); ms=np.full((ny,ny),np.nan); av=ms.copy(); bs=ms.copy(); ch=ms.copy()
for i in range(ny):
    for j in range(ny):
        f=np.array([C[b][i,j] for b in B]); e=np.array([c['ER'][b]*n*1.6 for b in B])
        if R[i,j]>42 or f[4]<3*e[4] or R[i,j]<7: continue
        e=np.hypot(e,.06*abs(f)); q,nn=s.fit(f,e,z); q=np.where((s.ag>=.2)[:,None],q,1e9); p=np.exp(-.5*(q-q.min())); ms[i,j]=np.log10((p*nn*s.ms[:,None]).sum()/p.sum()); av[i,j]=(p*s.AV[None]).sum()/p.sum(); bs[i,j]=np.log10((p*nn*s.sf[:,None]).sum()/p.sum()+1e-9); ch[i,j]=q.min()
ok=np.isfinite(ms); A=(n*kpc)**2; print('cells',ok.sum(),'cell %.2f kpc'%(n*kpc),'median chi2',np.median(ch[ok]).round(1)); print('sum of stars outside center log %.2f'%np.log10((10**ms[ok]).sum()))
for a,b in((7,14),(14,21),(21,28),(28,36)):
    k=ok&(R>=a)&(R<b); k2=k&(Y>-22) 
    if k.sum(): print('%.1f-%.1f kpc: stars log per kpc2 %.2f  dust AV %.2f +- %.2f  births per kpc2 log %.2f'%(a*kpc,b*kpc,np.log10((10**ms[k]).mean()/A),np.median(av[k]),av[k].std()/k.sum()**.5,np.log10((10**bs[k]).mean()/A)))
f,ax=plt.subplots(1,4,figsize=(21,5)); ex=(N_:=len(xx)//2*.055,-N_,-N_,N_)
br=-2.5*np.log10(np.where(GF(M['F158'],1.6)>2.5*c['ER']['F158']/3,GF(M['F129'],1.6)/GF(M['F158'],1.6),np.nan)); 
for a,(im,t,kw) in zip(ax,((np.arcsinh(GF(M['F158']+M['F184'],.8)/.01),'starlight (F158+F184), quasar removed',dict(cmap='gray_r',vmin=-.2)),(br,'color F129 - F158 (redder is larger)',dict(cmap='viridis',vmin=.2,vmax=1)),(ms-np.log10(A),'stars, log suns per sq kpc',dict(cmap='viridis')),(av,'dust (magnitudes)',dict(cmap='viridis',vmin=0,vmax=3)))): h=a.imshow(im,origin='lower',extent=ex,**kw); plt.colorbar(h,ax=a,fraction=.046); a.set_xlim(2.9,-2.9); a.set_ylim(-2.9,2.9); a.set_title(t,fontsize=10); a.set_xlabel('arcsec east')
plt.tight_layout(); plt.savefig('giant-disk-maps.png',dpi=90)
g=GF(M['F158'],.7); o=(R0<40)&m; rot=g[::-1,::-1]; inn=R0<9
for lab,u in(('whole',(R0<36)),('without center',(R0<36)&~inn)): v=u&m&m[::-1,::-1]; sky=c['ER']['F158']*.4; print('asymmetry',lab,'%.2f'%(abs(g-rot)[v].sum()/2/abs(g[v]).sum()-sky*.56*1.4*v.sum()/2/abs(g[v]).sum()))
cg=[np.where(m,M['F158'],M['F158'][::-1,::-1])[R0<r].sum() for r in range(1,41)]; r_=lambda q:np.interp(q*cg[-1],cg,np.arange(1,41)); print('r20 r50 r80 kpc',[round(r_(q)*kpc,1) for q in(.2,.5,.8)],'concentration %.2f'%(5*np.log10(r_(.8)/r_(.2))))
q=GF(M['F106']+M['F129']+M['F087'],1.)-GF(M['F106']+M['F129']+M['F087'],5); nz=1.48*np.median(abs(q[R0>55]-np.median(q[R0>55]))); P=np.argwhere((q==maximum_filter(q,7))&(q>5*nz)&(R0<45)&(R0>8)); print('clumps'); ap=lambda y,x,r:np.hypot(yy-y,xx-x)<r
for a,b in P:
    y,x=a-len(yy)//2,b-len(xx)//2; F=[]; E=[]
    for t in B: rg=ap(y,x,9)&~ap(y,x,5.5); F.append((M[t][ap(y,x,3.5)]-np.median(M[t][rg])).sum()); E.append(c['ER'][t]*ap(y,x,3.5).sum()**.5*1.6)
    F,E=np.array(F),np.array(E); e=np.hypot(E,.08*abs(F)); ql={float(zz):round(float(s.fit(F,e,zz)[0].min()),1) for zz in(.5,.8,1.,1.5,2.,2.2739,2.5665,3.)}; qq,nn=s.fit(F,e,z); p=np.exp(-.5*(qq-qq.min())); print('E %.2f N %.2f" (%.1f kpc) %.1f sigma'%(-x*.055,y*.055,np.hypot(x,y)*kpc,q[a,b]/nz),'uJy',F.round(2),'log stars %.1f'%np.log10((p*nn*s.ms[:,None]).sum()/p.sum()),'misfit by z',ql)
for b,an in(('F158',[9,-3,22,38,55,72,70,64]),('F184',[1,9,24,33,47,71,74,80])): r=np.arange(10,32,3); po=np.polyfit(np.radians(an),np.log(r),1); print(b,'pitch angle %.0f deg'%np.degrees(np.arctan(po[0])))
