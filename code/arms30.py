import io,contextlib,re; s=open('study30.py').read(); s1=s.split('# stars')[0]; 
with contextlib.redirect_stdout(io.StringIO()): exec(s1)
def ph(q,mo,c0=0):
    o=[]
    for rr in range(10,32,3):
        th=np.linspace(0,2*np.pi,180,endpoint=False); p=[N+rr*np.sin(th),N+rr*np.cos(th)]; v=map_coordinates(q,p,order=1); ok=map_coordinates(m.astype(float),p,order=0)>.5; X=np.c_[np.ones(ok.sum()),np.cos(mo*th[ok]),np.sin(mo*th[ok])]; a=np.linalg.lstsq(X,v[ok],rcond=None)[0]; o.append((np.hypot(a[1],a[2]),np.angle(a[1]+1j*a[2]),a[0]))
    return np.array(o)
for b in('F087','F106','F129','F158','F184'):
    o=ph(GF(sub[b],1),2); a=np.degrees(np.unwrap(o[:,1])/2); amp=o[:,0]/o[:,2]; k=S[b]-np.median(S[b]); rng=np.random.default_rng(0); nz=[]
    for _ in range(150):
        y,x=rng.integers(80,1190,2); nz.append(ph(GF(k[y-N:y+N+1,x-N:x+N+1],1),2)[:,0])
    print(b,'angle',a.round(0),'strength',amp.round(2),'S/N vs blank sky',(o[:,0]/np.median(nz,0)).round(1))
