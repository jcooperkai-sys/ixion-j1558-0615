"""Is up north in the stack around quasar 30? Match stack sources to Gaia and Legacy positions both ways."""
import numpy as np,subprocess; from scipy.ndimage import gaussian_filter as G,maximum_filter
S=np.load('cut/deep_dq30w.npz'); k=S['F106']-np.median(S['F106']); q=G(k,1); P=np.argwhere((q==maximum_filter(q,25))&(q>15*1.48*np.median(abs(q)))); e,n=-(P[:,1]-636)*.055,(P[:,0]-636)*.055
t=subprocess.run(['curl','-sG','-m','120','https://gea.esac.esa.int/tap-server/tap/sync','--data-urlencode','REQUEST=doQuery','--data-urlencode','LANG=ADQL','--data-urlencode','FORMAT=csv','--data-urlencode',"QUERY=select ra,dec,phot_g_mean_mag,pmra,pmdec from gaiadr3.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',239.574758,6.250624,0.011))"],capture_output=True).stdout.decode(); print(t[:600])
for l in t.split('\n')[1:]:
    if not l: continue
    v=l.split(','); E=(float(v[0])-239.574758)*np.cos(np.radians(6.25))*3600; N=(float(v[1])-6.250624)*3600; print('G',v[2],'E,N %.2f %.2f'%(E,N),'nearest as is %.2f'%np.hypot(e-E,n-N).min(),'flipped %.2f'%np.hypot(e-E,n+N).min())
