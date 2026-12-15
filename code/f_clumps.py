"""Clump fluxes on sharpness-matched images. Errors are the scatter of the same aperture at other angles at the same radius."""
import os; os.environ['SPS_HOME']='x'
import pickle,numpy as np,sps30 as s; from scipy.ndimage import gaussian_filter as GF
c=pickle.load(open('gd/core.pkl','rb')); B=list(c['MAP']); M=c['MAP']; R0,yy,xx,m=c['R0'],c['yy'],c['xx'],c['m']
sg=dict(F062=1.9,F087=1.8,F106=1.6,F129=1.4,F158=1.1,F184=.8); K={b:GF(M[b],sg[b]) for b in B}
P=[(-.49,.11),(.60,.66),(-.22,-.88),(.82,-.60),(-1.54,.55),(1.43,-1.65)]; Z=[1.5,1.8,2.,2.2739,2.5665,3.]
def ap(y,x):
    d=np.hypot(yy-y,xx-x); i=d<3.5; o=(d<9)&(d>=5.5); return [K[b][i].sum()-np.median(K[b][o])*i.sum() for b in B]
tot=np.zeros(len(Z))
for e,n in P:
    x,y=-e/.055,n/.055; r=np.hypot(x,y); t0=np.arctan2(y,x); F=np.array(ap(y,x)); W=[]
    for t in np.linspace(0,2*np.pi,40,endpoint=False):
        a,b=r*np.sin(t),r*np.cos(t)
        if min(np.hypot(a-n_/.055,b+e_/.055) for e_,n_ in P)<6: continue
        i=np.hypot(yy-a,xx-b)<3.5
        if (~m[i]).any(): continue
        W.append(ap(a,b))
    W=np.array(W); sd=1.48*np.median(abs(W-np.median(W,0)),0); E=np.hypot(sd,.05*abs(F)); q=[s.fit(F,E,z)[0].min() for z in Z]; tot+=q
    print(e,n,'n',len(W),'F',F.round(3),'E',E.round(3),'chi2',np.round(q,1))
print(Z,'sum',tot.round(1))
