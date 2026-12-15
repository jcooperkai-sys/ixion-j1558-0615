# Data products

Copy or link `gd/` and `cut/` into your working folder; the scripts read them by those relative names.

## gd/ (calibration, catalogs and archive query results around the quasar)

- `scale.json`: Roman flux-scale ratios (listed over expected flux) per band: [ratio, error, scatter].
- `cal_ls.csv`, `cal_2m.csv`, `cal_uk.csv`, `wide2m.csv`, `widels.csv`: Legacy Surveys, 2MASS and UKIDSS stars used to set the flux scale.
- `hood.csv`, `hood.npz`, `grp.csv`, `lsfield.csv`, `lsgal.csv`, `nsc.csv`, `sdss.csv`: galaxies and stars around the quasar, for the environment test.
- `desi_qso.csv`, `desi_near.csv`: DESI sources near the position.
- `cfht.csv`, `cfht_lc.csv`, `cfht_mp.csv`: public CFHT exposure listing and the measured light curve points.
- `*.txt`: single-object archive queries (Gaia, WISE, CatWISE, NEOWISE, unWISE, Pan-STARRS, GALEX, ZTF, dust map).

## cut/

- `deep_dq30.npz`: Roman cutouts (181 x 181 pixels, 0.055 arcsec) in F062, F087, F106, F129, F158 and F184.
- `sp30.npz`: DESI DR1 spectrum (`w` wavelength, `F` flux, `v` inverse variance as saved by `sp30.py`).
- `lo30.fits`, `vlass_dq30_*.fits`: radio cutouts.

Units and exact column meanings are defined by the scripts that write and read each file.
