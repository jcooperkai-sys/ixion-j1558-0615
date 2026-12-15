"""Calibrated quasar and disk light. Quasar in star units (1 arcsec aperture, star scale). Disk total, ring and clumps. Saves quasar-free maps in microjansky."""
import io,contextlib,json,pickle; s1=open('study30.py').read().split("print('total uJy")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(s1)
SC=json.load(open('gd/scale.json')); Qc={}; Dt={}; Rg={}; MAP={}; ER={}
def star_gain(b):
    k=S[b]-np.median(S[b]); o=[]
    for y,x in ST[:4]:
        r=np.hypot(*np.mgrid[-45:46,-45:46]); t=k[y-45:y+46,x-45:x+46] if min(y,x)>46 and max(y,x)<1226 else None
        if t is None: continue
        t=t-np.median(t[(r>28)&(r<40)]); o.append(t[r<18].sum()/t[r<6].sum())
    return np.median(o)
apl=.965
for b in S.files:
    s=SC[b][0]; g=star_gain(b); f=np.where(m,sub[b],sub[b][::-1,::-1]); Qc[b]=(Q[b][0]*g/s,np.hypot(Q[b][1]*g/s,.04*Q[b][0]*g/s)); gal=apl/s; MAP[b]=sub[b]*A*gal; sky=1.48*np.median(abs(S[b]-np.median(S[b])))*A*gal; ER[b]=sky; Dt[b]=(f[R0<40].sum()*A*gal,np.hypot(3*sky*(R0<40).sum()**.5,.03*f[R0<40].sum()*A*gal)); ann=(R0<34)&(R0>9)&m; Rg[b]=(sub[b][ann].sum()*A*gal,2.5*sky*ann.sum()**.5)
pickle.dump(dict(Q=Qc,D=Dt,R=Rg,MAP=MAP,ER=ER,m=m,R0=R0,xx=xx,yy=yy),open('gd/core.pkl','wb'))
if __name__=='__main__':
    for b in S.files: print(b,'gain %.2f'%star_gain(b),'quasar %.2f+-%.2f (AB %.2f)'%(*Qc[b],23.9-2.5*np.log10(Qc[b][0])),' disk %.2f+-%.2f (AB %.2f)'%(*Dt[b],23.9-2.5*np.log10(Dt[b][0])),' ring %.2f+-%.2f'%Rg[b])
    print('quasar vs Legacy r 12.05 uJy, z 13.29: fade factor r %.2f z %.2f'%(12.05/np.exp(np.interp(np.log(.642),np.log([.62,.87]),np.log([Qc['F062'][0],Qc['F087'][0]]))),(13.29-Dt['F087'][0]*.5)/Qc['F087'][0]))
