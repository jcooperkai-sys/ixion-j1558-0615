"""Multi-band view of one sky position. Usage: color.py tag ra dec half_arcsec"""
from rc import *
from PIL import Image,ImageDraw
import sys,concurrent.futures as cf
ORD=['F062','F087','F106','F129','F146','F158','F184','F213']
def bands(ra,de,h=7.,every=False):
    l=pd.read_parquet(W+'l3.pq'); l['cell']=l.obs_id.str.extract(r'_(\d+[pm]\d+x\d+y\d+)_')[0]; g=pd.read_parquet(W+'reg.pq')
    d=np.hypot((g.cra-ra)*np.cos(np.radians(de)),g.cdec-de)*60; near=g[d<3.4].assign(d=d).sort_values('d').cell; H=int(h/.055); out={}
    def one(f):
        n=0;R=[]
        for c in near:
            for o in l[(l.cell==c)&(l.filters==f)&l.proposal_id.notna()].sort_values('t_exptime',ascending=False).obs_id.pipe(lambda s:s.iloc[:3].tolist()+s.iloc[3:].sample(min(5,max(0,len(s)-3)),random_state=1).tolist()):
                try:
                    x,y,s=xy(o,ra,de)
                    if not(40<x<4960 and 40<y<4960): break
                    k=cut(o,x,y,H); m=np.isfinite(k)&(k!=0)
                    if m[H-15:H+16,H-15:H+16].mean()<.97 or m.mean()<.8: continue
                    R.append((o,k[:,::-1] if s>0 else k))
                    if not every: return f,R
                    if len(R)>=every: return f,R
                except FileNotFoundError: break
                except Exception as e: pass
        return f,R
    with cf.ThreadPoolExecutor(8) as ex:
        for f,R in ex.map(one,ORD):
            if R: out[f]=R
    return out
def norm(k):
    k=np.nan_to_num(k.astype('f4')); e=np.r_[k[:8].ravel(),k[-8:].ravel()]; b=np.median(e); return k-b,1.48*np.median(abs(e-b))+1e-9
def grey(k,size=300):
    d,s=norm(k); H=len(d)//2; p=max(np.percentile(d[H-25:H+26,H-25:H+26],99.5)/s,12); return Image.fromarray((np.clip(np.arcsinh(d/s/2)/np.arcsinh(p/2)*.93+.05,0,1)*255).astype('u1')).resize((size,size),3)
def rgb(B,size=300):
    f=[b for b in ORD if b in B]
    if len(f)<2: return None
    t=[f[-1],f[len(f)//2],f[0]] if len(f)>2 else [f[1],None,f[0]]; D=[norm(B[x][0][1]) if x else None for x in t]
    if D[1] is None: D[1]=((D[0][0]/D[0][1]+D[2][0]/D[2][1])/2,1.)
    D=[d/s for d,s in D]; n=min(len(d) for d in D); I=sum(D)/3; H=n//2; p=max(np.percentile(I[H-25:H+26,H-25:H+26],99.7),12); st=np.arcsinh(np.maximum(I,0)/2)/np.arcsinh(p/2)/np.maximum(I,.5)
    return Image.fromarray((np.clip(np.dstack([d*st for d in D])+.04,0,1)*255).astype('u1')).resize((size,size),3)
def strip(tag,ra,de,h):
    B=bands(ra,de,h); n=len(B)+1; im=Image.new('RGB',(n*303,316),'white'); D=ImageDraw.Draw(im); c=rgb(B)
    if c: im.paste(c,(0,15))
    D.text((2,1),f'{tag} {ra:.5f} {de:.5f} {2*h:.0f}" color',fill=0)
    for i,(f,R) in enumerate(B.items()): im.paste(grey(R[0][1]),((i+1)*303,15)); D.text(((i+1)*303,1),f+' '+R[0][0][:22],fill=0)
    return im,B
if __name__=='__main__':
    im,B=strip(sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4])); im.save(W+f'sheets/c_{sys.argv[1]}.png'); print({f:R[0][0] for f,R in B.items()})
