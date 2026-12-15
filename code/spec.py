"""Fetch DESI DR1 spectra by target id."""
import warnings; warnings.filterwarnings('ignore')
import numpy as np,pandas as pd
def get(ids):
    from sparcl.client import SparclClient; c=SparclClient(); f=c.find(outfields=['sparcl_id','specid','redshift','spectype','ra','dec','data_release','specprimary'],constraints={'specid':[int(i) for i in ids],'data_release':['DESI-DR1','DESI-EDR']},limit=500); r=c.retrieve(uuid_list=f.ids,include=['specid','wavelength','flux','ivar','redshift','data_release','specprimary','ra','dec','spectype'],dataset_list=['DESI-DR1','DESI-EDR']); return r.records
if __name__=='__main__':
    d=pd.read_parquet('desi.pq'); P={'ixion':(239.574758,6.250624)}; ID={}
    for n,(a,b) in P.items():
        q=np.hypot((d.mean_fiber_ra-a)*np.cos(np.radians(b)),d.mean_fiber_dec-b)*3600; 
        for _,r in d[q<4].iterrows(): print(n,r.targetid,round(r.z,5),r.spectype,r.survey,r.program,'E,N offset',round((r.mean_fiber_ra-a)*np.cos(np.radians(b))*3600,2),round((r.mean_fiber_dec-b)*3600,2)); ID[int(r.targetid)]=n
    R=get(list(ID)); out={}
    for r in R: print(ID[r.specid],r.data_release,r.specprimary,len(r.wavelength),r.redshift); out.setdefault(ID[r.specid]+('' if ID[r.specid] not in out else '_b'),np.array([r.wavelength,r.flux,r.ivar,np.full(len(r.flux),r.redshift)]))
    np.savez('cut/desispec.npz',**out)
