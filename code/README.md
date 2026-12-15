# Code

Flat folder, as the scripts were run. Run from a working folder that holds `gd/` and `cut/` (see `../data/README.md`) with `IXION_WORK` set to its path.

## Order

1. **Selection** (`desi.py`, `dsel.py`, `speclist.py`, `spec.py`, `sp30.py`, `lines.py`): DESI quasars on public Roman images, the spectrum of this one, and the line measurements.
2. **First look** (`color.py`, `psf30.py`, `disk30.py`, `size30.py`, `fig30.py`): multi-band view, quasar removal with star shapes, disk fit per band, size and center.
3. **Checks** (`northcheck.py`, `abs30.py`, `gas30.py`, `dla30.py`, `alt30.py`, `rankc.py`, `nedname.py`): image orientation, foreground absorber, hydrogen column with planted fakes, the dusty-foreground alternative, rank among quasars, prior-report check.
4. **Study** (`study30.py`, `sps30.py`, `arms30.py`, `fig30b.py`): stars, dust, light profile, two-armed pattern, tilt.
5. **Giant-disk study** (`a_*.py` through `f_*.py`): archives and brightness history (`a_*`, `b_time.py`), calibrated light and mass (`b_core.py`, `b_sps.py`), surroundings and maps (`c_*`), archive spectrum searches (`d_*`, `e_last.py`), planted-disk test and clump colors (`f_inject.py`, `f_clumps.py`). `c_scale.py` measures the Roman flux scale from stars in the same picture.
6. **Paper figures** (`p_fig.py`, `p_map.py`).

Shared helpers: `rc.py` (Roman cutouts from the public copy), `dl.py` (Data Lab SQL), `photoz.py` (colour redshift), `spherex.py`.

The flux scale of Roman images differs by program and was measured from stars in the same picture before any brightness was quoted; `c_scale.py` is the script for it.
