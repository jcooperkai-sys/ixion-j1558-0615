"""Quasar + disk fit per band, disk light without the quasar, size, center, and distance from color."""
import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import shift,gaussian_filter; from scipy.signal import fftconvolve; from scipy.optimize import least_squares
from photoz import fit,Z
S=np.load('cut/deep_dq30w.npz'); A=.0711; H=636; R=30; ST=[(840,550),(47,674),(258,140),(845,912),(1242,625)]
g=np.mgrid[-R:R+1,-R:R+1]; rr=np.hypot(*g)
def psf(k,use=ST):
    T=[]
    for y,x in use:
        if min(y,x)<R+4 or max(y,x)>1273-R-5: continue
        s=k[y-R-3:y+R+4,x-R-3:x+R+4]; gg=np.mgrid[-R-3:R+4,-R-3:R+4]
        yy=xx=0.
        for _ in range(6): w=np.clip(s,0,None)*(np.hypot(gg[0]-yy,gg[1]-xx)<4); yy,xx=(w*gg[0]).sum()/w.sum(),(w*gg[1]).sum()/w.sum()
        t=shift(s,(-yy,-xx),order=3)[3:-3,3:-3]; t=t-np.median(t[rr>22]); T.append(t/t[rr<6].sum())
    p=np.median(T,0); p[rr>22]=0; return p/p[rr<6].sum(),len(T)
N=70; py,px=np.mgrid[-N:N+1,-N:N+1]
PA={}
def streak(): # polygon mask of the two lines, picture frame (row up = north)
    return None
out={}; RES={}
def ser(v):
    f,x,y,lr,q,th,ln=v; re,n=np.exp(lr),np.exp(ln); dx,dy=px-x,py-y; a=dx*np.cos(th)+dy*np.sin(th); c=-dx*np.sin(th)+dy*np.cos(th); r=np.sqrt(a*a*q+c*c/q+.1); bn=2*n-.333; t=np.exp(-bn*((r/re)**(1/n)-1)); return f*t/t.sum()
def pt(f,x,y,p): return f*shift(np.pad(p,N-R),(y,x),order=3)
base={}
for b in S.files:
    k=S[b]; far=np.hypot(*np.mgrid[-N:N+1,-N:N+1])>60; c=k[H-N:H+N+1,H-N:H+N+1]; c=c-np.median(c[far]); sky=1.48*np.median(abs(k-np.median(k[k!=0]))); p,n=psf(k-np.median(k[k!=0])); base[b]=(c,sky,p)
    print(b,'stars',n,'sky',round(float(sky*A),4))
c,sky,p=base['F158']; mask=np.ones(c.shape,bool); yy,xx=py,px
m=~((yy<-22)&(xx<4)&(xx>-34)); m&=~(np.hypot(xx-42,yy-47)<9); m&=~(np.hypot(xx-50,yy+27)<11); m&=np.hypot(xx,yy)<60
def run(b,v0,free,point=True):
    c,sky,p=base[b]
    def mod(v): 
        o=fftconvolve(ser(v[:7]),p/p.sum(),'same')+v[10]
        return o+(pt(v[7],v[8],v[9],p) if point else 0)
    lo=np.array([0,-25,-25,np.log(3),.2,-4,np.log(.2),0,-4,-4,-1]); hi=np.array([1e4,25,25,np.log(60),1,4,np.log(6),1e4,4,4,1]); v=np.array(v0,float); fr=np.array(free)
    def f(u): w=v.copy(); w[fr]=u; return ((mod(w)-c)[m]/sky)
    o=least_squares(f,np.clip(v[fr],lo[fr]+1e-6,hi[fr]-1e-6),bounds=(lo[fr],hi[fr]),max_nfev=200); v[fr]=o.x; J=np.linalg.pinv(o.jac.T@o.jac); return v,2*o.cost,np.sqrt(np.diag(J)),mod(v)
v0=[60,0,0,np.log(18),.8,0,0,60,0,0,0]; geo={}
for b in('F158','F184'):
    v,c2,e,M=run(b,v0,np.arange(11)); geo[b]=v; w,c3,_,_=run(b,v0,np.arange(7).tolist()+[10],point=False)
    print(b,'disk %.2f uJy point %.2f uJy; re %.2f" n %.2f axis %.2f; disk center minus quasar %.2f,%.2f" (rows,cols) +- %.2f,%.2f; chi2 %.0f/%d ; no point %.0f'%(v[0]*A,v[7]*A,np.exp(v[3])*.055,np.exp(v[6]),v[4],(v[2]-v[8])*.055,(v[1]-v[9])*.055,e[2]*.055,e[1]*.055,c2,m.sum(),c3))
g0=geo['F158']; P={}; Q={}; f,ax=plt.subplots(3,6,figsize=(24,12.5))
for i,b in enumerate(S.files):
    v=g0.copy(); v,c2,e,M=run(b,v,[0,7,8,9,10]); c,sky,p=base[b]; qo=c-pt(v[7],v[8],v[9],p)-v[10]
    ann=(np.hypot(yy-1,xx)<34)&(np.hypot(yy-v[8],xx-v[9])>9)&m; full=(np.hypot(yy-1,xx)<34)&m; rng=np.random.default_rng(2); B=[]
    k=S[b]-np.median(S[b])
    for _ in range(400):
        y,x=rng.integers(80,1190,2); t=k[y-N:y+N+1,x-N:x+N+1]; B.append(t[ann].sum()-np.median(t[~full])*ann.sum())
    B=np.array(B); B=B[abs(B-np.median(B))<4*1.48*np.median(abs(B-np.median(B)))]; s=1.48*np.median(abs(B-np.median(B)))
    P[b]=(qo[ann].sum()*A,s*A); Q[b]=(v[7]*A,max(e[1]*A,.02*v[7]*A)); print(b,'model disk %.2f quasar %.2f  disk ring r 0.5-1.9" %.2f +- %.2f uJy'%(v[0]*A,v[7]*A,*P[b]))
    for r,im in enumerate((c,qo,c-M)): ax[r,i].imshow(np.arcsinh(gaussian_filter(im,.8)/sky),origin='lower',cmap='gray_r',vmin=-1,vmax=3.2); ax[r,i].axis('off'); ax[r,i].set_title(b+(' data',' quasar removed',' all removed')[r])
plt.tight_layout(); plt.savefig('sheets/disk30.png',dpi=55)
import pickle; pickle.dump((P,Q,g0),open('cut/disk30.pkl','wb'))
for fl in(.05,.1): c,X,bb,ff,ee=fit(P,None,f'disk floor {fl}',fl); print('chi2 at 2.274 %.2f at 2.567 %.2f'%tuple(np.interp([2.2739,2.5665],Z,c)),'z<1.5 best %.1f'%c[Z<1.5].min(),[(round(float(z),2),round(float(q),1)) for z,q in zip(Z[::8],c[::8])])
