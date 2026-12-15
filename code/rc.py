"""Fast Roman coadd cutouts from the public S3 copy, one reused connection per thread."""
import pandas as pd,numpy as np,os,re,struct,threading,http.client,functools,ssl,subprocess,urllib.parse
import lz4.block
W=os.environ.get('IXION_WORK',os.getcwd())+'/'; B='stpubdata.s3.amazonaws.com'; T=threading.local()
try: ssl.create_default_context()
except Exception: pass
def get(path,a,b):
    h={'Range':f'bytes={a}-{b}' if b is not None else f'bytes={a}'}
    for k in range(4):
        try:
            if getattr(T,'c',None) is None: T.c=http.client.HTTPSConnection(B,timeout=30)
            T.c.request('GET',path,headers=h); r=T.c.getresponse(); d=r.read()
            if r.status in (200,206): return d
            if r.status in (403,404): raise FileNotFoundError(path)
        except FileNotFoundError: raise
        except Exception: T.c=None
    raise IOError(path)
def P(o): return f'/roman/public/{o[2:6]}/L3/{o}_coadd.asdf'
INF={}
def info(o):
    if o in INF: return INF[o]
    p=P(o); y=get(p,0,300_000).decode(errors='replace'); n=int(re.search(r'\n  data: !core/ndarray-[\d.]+\s+source: (\d+)',y)[1]); m=re.search(r'\n  data: !.*?shape: \[(\d+), (\d+)\]',y,re.S)
    i=y.find('\n      rotation_matrix:'); wb=y[y.rfind('\n    wcsinfo:',0,i):i+400]; f=lambda k:float(re.search(r'\n      '+k+r': ([-\d.e]+)',wb)[1])
    wi={k:f(k) for k in ('ra_ref','dec_ref','x_ref','y_ref','pixel_scale_ref')}; wi['R']=np.array([float(v) for v in re.findall(r'-?\d+\.\d+(?:e-?\d+)?',wb[wb.find('rotation_matrix'):])[:4]]).reshape(2,2)
    t=get(p,'-8000',None).decode(errors='replace'); i=t.rfind('#ASDF BLOCK INDEX'); off=[int(x) for x in re.findall(r'(\d+)',t[i:].split('---')[1])][n]
    h=get(p,off,off+63); hs=struct.unpack('>H',h[4:6])[0]; fl,c,al,us,ds=struct.unpack('>I4sQQQ',h[6:38]); INF[o]=dict(w=wi,p=p,s=off+6+hs,c=c,nx=int(m[2]),ny=int(m[1]),us=ds,fr=[(0,off+6+hs)],size=al); return INF[o]
def rows(o,y0,y1):
    I=info(o); nx=I['nx']; a,b=y0*nx*4,y1*nx*4
    if I['c']==b'\0\0\0\0': return np.frombuffer(get(I['p'],I['s']+a,I['s']+b-1),'<f4').reshape(-1,nx)
    fr=I['fr']; un=I.get('un')
    while fr[-1][0]<b and fr[-1][0]<I['us']:
        pos,q=fr[-1]; z=get(I['p'],q,q+7); n=struct.unpack('>I',z[:4])[0]; u=struct.unpack('<I',z[4:8])[0]; I['un']=u; fr.append((pos+u,q+4+n))
    k0=max(i for i,f in enumerate(fr) if f[0]<=a); k1=min(i for i,f in enumerate(fr) if f[0]>=b)
    raw=get(I['p'],fr[k0][1],fr[k1][1]-1); out=b''; base=fr[k0][1]
    for i in range(k0,k1): out+=lz4.block.decompress(raw[fr[i][1]-base+4:fr[i+1][1]-base])
    s=a-fr[k0][0]; return np.frombuffer(out[s:s+b-a],'<f4').reshape(-1,nx)
def cut(o,x,y,h=90):
    I=info(o); X,Y=int(round(x)),int(round(y)); out=np.full((2*h+1,2*h+1),np.nan,'f4'); y0,y1=max(0,Y-h),min(I['ny'],Y+h+1); x0,x1=max(0,X-h),min(I['nx'],X+h+1)
    R=rows(o,y0,y1)[:,x0:x1]; out[y0-Y+h:y1-Y+h,x0-X+h:x1-X+h]=R; return out
def tan(ra,de,r0,d0):
    ra,de,r0,d0=map(np.radians,(ra,de,r0,d0)); c=np.sin(d0)*np.sin(de)+np.cos(d0)*np.cos(de)*np.cos(ra-r0)
    return np.cos(de)*np.sin(ra-r0)/c*206264.806,(np.cos(d0)*np.sin(de)-np.sin(d0)*np.cos(de)*np.cos(ra-r0))/c*206264.806
def affine(reg,r0,d0,N=5000):
    c=np.array([float(v) for v in re.findall(r'-?\d+\.\d+(?:[eE]-?\d+)?',reg)][:8]).reshape(4,2); X=np.array(tan(c[:,0],c[:,1],r0,d0)).T
    Q=np.array([[N,0],[N,N],[0,N],[0,0]])-.5; A=np.c_[X,np.ones(4)]; s=np.linalg.lstsq(A,Q,rcond=None)[0]; return s,np.abs(A@s-Q).max()
def pix(row,ra,de):
    s,_=affine(row.reg,row.cra,row.cdec); x,y=tan(ra,de,row.cra,row.cdec); return np.c_[x,y,np.ones(np.size(x))]@s

def xy(o,ra,de):
    w=info(o)['w']; a,b=tan(ra,de,w['ra_ref'],w['dec_ref']); v=np.linalg.solve(w['R'],np.array([a,b]))/3600/w['pixel_scale_ref']; return v[0]+w['x_ref'],v[1]+w['y_ref'],w['R'][0,0]
