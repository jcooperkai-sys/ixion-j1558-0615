"""Planted quasar plus disk on blank sky, measured exactly like the real object in F158. The planted quasar is one real star image, the model uses the others."""
import io,contextlib,sys,numpy as np
with contextlib.redirect_stdout(io.StringIO()): exec(open('disk30.py').read().split("v0=[60")[0])
b='F158'; k=S[b]-np.median(S[b][S[b]!=0]); D0=base[b][2]; rng=np.random.default_rng(7); sp=[]
from scipy.ndimage import gaussian_filter as GF
g5=GF(k,2); 
while len(sp)<4:
    y,x=rng.integers(150,1120,2)
    if np.hypot(y-H,x-H)<230 or any(np.hypot(y-a,x-c)<150 for a,c in sp): continue
    if np.percentile(g5[y-45:y+46,x-45:x+46],99.5)<6*1.48*np.median(abs(g5)): sp.append((y,x))
print('blank spots',len(sp)); rr70=np.hypot(py,px); out=[]
def one(s): 
    y,x=s; t=k[y-R:y+R+1,x-R:x+R+1]; t=shift(t,(-np.clip((np.clip(t,0,None)*(rr<4)*g[0]).sum()/(np.clip(t,0,None)*(rr<4)).sum(),-2,2),-np.clip((np.clip(t,0,None)*(rr<4)*g[1]).sum()/(np.clip(t,0,None)*(rr<4)).sum(),-2,2)),order=3); t=t-np.median(t[rr>24]); t=t*(rr<23); return t/t[rr<6].sum()
stars=[s for s in ST if min(s)>R+4 and max(s)<1273-R-5]; K=.0711*8.22*.055
def measure(c,p):
    sky=base[b][1]; base['t']=(c,sky,p); o=run('t',[60,0,0,np.log(18),.8,0,0,60,0,0,0],np.arange(11))[0]; q=c-pt(o[7],o[8],o[9],p); R0=np.hypot(py-o[1],px-o[2]) if 0 else np.hypot(py,px); mm=~m&(rr70<60); fl=np.where(mm,q[::-1,::-1],q); rs=np.arange(2,45,.5); cg=np.array([fl[R0<t].sum()*A for t in rs]); T=np.interp(40,rs,cg); return T,np.interp(T/2,cg,rs)*.055*8.22,np.interp(T*.8,cg,rs)*.055*8.22,o[7]*A
for re in(0,1.5,3,4.4,6,8.5,10):
    v=[]
    for i,(y,x) in enumerate(sp):
        st=stars[i%len(stars)]; p,_=psf(k,[s for s in ST if s!=st]); c=k[y-N:y+N+1,x-N:x+N+1]-np.median(k[y-N:y+N+1,x-N:x+N+1][rr70>60]); inj=3.45/A*np.pad(one(st),N-R)
        if re: h=re/8.22/.055; dd=np.hypot(px*np.cos(.7)+py*np.sin(.7),(-px*np.sin(.7)+py*np.cos(.7))/.8)*np.sqrt(.8); e=np.exp(-1.678*dd/h); inj=inj+fftconvolve(12./A*e/e.sum(),p/p.sum(),'same')
        v.append(measure(c+inj,p))
    v=np.array(v); print('planted disk 12 uJy' if re else 'quasar only','half-light',re,'kpc -> total',v[:,0].round(1),'r50',v[:,1].round(1),'r80',v[:,2].round(1),'quasar (3.45 in)',v[:,3].round(2),flush=True)
T=measure(base[b][0],base[b][2]); print('real object',np.round(T,2))
