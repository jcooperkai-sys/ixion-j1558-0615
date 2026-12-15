# Data access

Every input is public. Nothing here needs a login. Coordinates: RA 239.574758, Dec +6.250624 (ICRS).

| Input | Source | How it was fetched |
|---|---|---|
| Roman commissioning images, program 1020, six bands F062 to F184 | MAST / public S3 copy, `s3://stpubdata/roman/public/<id>/L3/<obs_id>_coadd.asdf` | `code/rc.py` reads cutouts by byte range. Example obs_id: `r01020_p_v01003001005001_239p06x40y55_f158`. Full frames are saved as `gd/full_<band>.npy` by `a_cal.py`. |
| Roman coadd index (`l3.pq`, `reg.pq`) | MAST Roman L3 listing | Not stored. Rebuild by listing public coadds with columns obs_id, proposal_id, filters, t_exptime and cell center RA and Dec. |
| DESI DR1 spectrum (target 39627939532248261) | NOIRLab SPARCL | `code/spec.py` (`from sparcl.client import SparclClient`), stored as `data/cut/sp30.npz` |
| Legacy Surveys DR9/DR10 Tractor | NOIRLab Data Lab, `https://datalab.noirlab.edu/query/query` anonymous SQL | `code/dl.py` |
| SDSS, Pan-STARRS DR2, GALEX, ZTF, WISE/unWISE/CatWISE/NEOWISE, 2MASS, UKIDSS, Gaia | IRSA TAP, MAST catalogs API, VizieR, Gaia TAP | `code/a_arch.py`, `a_var.py`, `b_time.py` and the query results in `data/gd/` |
| SPHEREx | IRSA / Data Lab `spherex.obscore` | `code/spherex.py` |
| CFHT and Subaru MegaPipe exposures (public only) | CADC | `code/d_cfht.py`, `d_mp.py`; the listing is `data/gd/cfht.csv` |
| LoTSS and VLASS radio cutouts | LoTSS DR2 and CIRADA/VLASS | stored as `data/cut/lo30.fits` and `data/cut/vlass_dq30_*.fits` |
| NED, SIMBAD and VizieR checks | CDS and IPAC | `code/nedname.py` |
| Archive spectrum search (ESO, ALMA, Keck, MAST, Gemini via CADC) with control positions | the archives' TAP services | `code/d_arch.py`, `d_arch2.py`, `e_last.py` |

The Data Lab scripts use the documented anonymous access token string `anonymous.0.0.anon_access`, which is public and carries no account.
