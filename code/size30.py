import numpy as np,io,contextlib,pickle
with contextlib.redirect_stdout(io.StringIO()): exec(open('disk30.py').read().split("v0=[60")[0])
from scipy.ndimage import gaussian_filter as GF,maximum_filter
from photoz import fit,Z
P,Q,g0=pickle.load(open('cut/disk30.pkl','rb')); kpc=dict(z2567=8.22,z2274=8.40)
# 1 size with fixed sky and exponential shape, and curve of growth with masked pixels filled from the opposite side
tot={}
for b in S.files:
    c,sky,p=base[b]; k=S[b]-np.median(S[b]); big=k[H-120:H+121,H-120:H+121]; r=np.hypot(*np.mgrid[-120:121,-120:121]); bg=np.median(big[(r>75)&(r<115)]); d=k[H-N:H+N+1,H-N:H+N+1]-bg
    q=d-pt(Q[b][0]/A,g0[8],g0[9],p); mir=q[::-1,::-1]; mm=~m&(np.hypot(xx,yy)<60); fl=np.where(mm,mir,q); fl=np.where(mm&(mm[::-1,::-1]),0,fl); R0=np.hypot(yy-1,xx)
    cg=[fl[R0<t].sum()*A for t in(10,15,20,25,30,35,40,45,50,55)]; tot[b]=cg
    print(b,'bg %.4f'%(bg*A),'growth uJy r=.55..3.0"',np.round(cg,1))
    if b in('F158','F184'):
        T=cg[7]; rs=np.arange(2,45,.5); g_=[fl[R0<t].sum()*A for t in rs]; hl=np.interp(T/2,g_,rs)*.055; r90=np.interp(T*.9,g_,rs)*.055; print('  total %.1f half radius %.2f" = %.1f kpc, 90%% radius %.2f" = %.1f kpc'%(T,hl,hl*8.22,r90,r90*8.22))
# 2 objects around
apn={'streak1':[(-28,-14),(-55,-27)],'streak2':[(-42,-2),(-57,-14)],'knot SE':[(-10,-12)]*2,'knot S':[(-12,3)]*2,'knot NW':[(9,27)]*2,'field':[(-27,50)]*2}
for n,((y0,x0),(y1,x1)) in apn.items():
    L=np.hypot(y1-y0,x1-x0)+1e-9; t=np.clip(((yy-y0)*(y1-y0)+(xx-x0)*(x1-x0))/L**2,0,1) if L>1 else 0; dist=np.hypot(yy-(y0+t*(y1-y0)),xx-(x0+t*(x1-x0))); ap=dist<4; ring=(dist>7)&(dist<10); F={}
    for b in S.files:
        c,sky,p=base[b]; q=c-pt(Q[b][0]/A,g0[8],g0[9],p); F[b]=(float((q[ap]-np.median(q[ring])).sum()*A),float(sky*A*ap.sum()**.5*1.6))
    print(n,{b:(round(a,2),round(s,2)) for b,(a,s) in F.items()}); fit(F,None,n,.07)
# 3 control: hide the same star shape on other stars of similar brightness; what does a bare star leave?
for (y,x) in[(637,636),(845,912),(766,80),(736,1189),(1242,625)]:
    o=[]
    for b in('F129','F158','F184'):
        if min(y,x)<62 or max(y,x)>1210: continue
        k=S[b]-np.median(S[b]); use=[s for s in ST if abs(s[0]-y)+abs(s[1]-x)>5]; p,_=psf(k,use); t=k[y-R:y+R+1,x-R:x+R+1]; best=None
        for dy in np.arange(-1.5,1.6,.25):
            for dx in np.arange(-1.5,1.6,.25):
                s=shift(p,(dy,dx),order=3); w=rr<5; a=(t*s)[w].sum()/(s*s)[w].sum(); e=((t-a*s)[w]**2).sum()
                if best is None or e<best[0]: best=(e,a,s)
        z=t-best[1]*best[2]; w=(rr>9)&(rr<30); o.append((b,'star %.1f left in ring %.2f uJy'%(best[1]*A,z[w].sum()*A)))
    print('quasar' if (y,x)==(637,636) else 'star',(y,x),o)
# 4 surface density of bright galaxies
k=GF(S['F158']-np.median(S['F158']),1.5); pk=np.argwhere((k==maximum_filter(k,25))&(k>6*1.48*np.median(abs(k)))); n=0
kk=S['F158']-np.median(S['F158']); G2=np.mgrid[-18:19,-18:19]; ap=np.hypot(*G2)<18
for y,x in pk:
    if 25<y<1247 and 25<x<1247 and kk[y-18:y+19,x-18:x+19][ap].sum()*A>10: n+=1
ar=(1222*.055/60)**2; print('objects >10 uJy in',round(ar,2),'sq arcmin:',n,'chance one sits within .13 arcsec of a given quasar %.1e'%(n/ar/3600*np.pi*.13**2))
