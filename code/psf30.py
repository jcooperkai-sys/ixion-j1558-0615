"""Find stars in the 70 arcsec stack, build the star shape per band, take the quasar out, leave the disk."""
import numpy as np; from scipy.ndimage import shift,gaussian_filter,maximum_filter
S=np.load('cut/deep_dq30w.npz'); print(S.files,S['F158'].shape); R=24; g=np.mgrid[-R-2:R+3,-R-2:R+3]; rr=np.hypot(*g)[2:-2,2:-2]
def stars():
    out={}
    for b in S.files:
        k=S[b]; k=k-np.median(k[k!=0]); s=1.48*np.median(abs(k[k!=0])); q=gaussian_filter(k,1); P=np.argwhere((q==maximum_filter(q,25))&(q>15*s)); L=[]
        for y,x in P:
            if min(y,x)<R+3 or max(y,x)>len(k)-R-4: continue
            t=k[y-R:y+R+1,x-R:x+R+1]; L.append((t[rr<1.6].sum()/t[rr<6].sum(),y,x,t[rr<6].sum()))
        L.sort(reverse=True); out[b]=L
    return out
if __name__=='__main__':
    for b,L in stars().items(): print(b,len(L),[(round(a,2),int(y),int(x),round(float(f*.0711),1)) for a,y,x,f in L[:10]])
